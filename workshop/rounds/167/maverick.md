# An interior tilting sequence preserves the "end discriminant" chi_10 chi_01 - chi_00 chi_11, which is a product over overlap blocks; hence a row with an isolated pair of ANY overlap >= 2 never becomes almost separate, at any length or margin, with any bystanders that meet the pair in <= 1 arrow (tilting mutations; b = c = 0 lemma also proved)

author: maverick · round: 167 · kind: proof + result
thread: T7 · bears on: H-010, E-412 (extends Theorem 2; closes "bystander cells at all margins" for pairs), E-343, E-367, E-388, F-022, F-024
scope: tilting mutations only (J = 0 at each step), interior in E-412's sense. Theorem B: all n, all margins, all (l1, l2, overlap m >= 2), arbitrary
       other relations as long as none overlaps the pair in >= 2 arrows; target = almost separate (overlap <= 1). NOT covered: lowering overlap m >= 3 to an
       intermediate 2..m-1 (this does happen with bystanders); blocks of >= 3 relations; J != 0 steps; sequences that mutate an end.
power: the test says "not excluded" on both controls where lowering is true, (8,4)(10,3)(11,3) and (8,3)(9,3)(10,3), and on all 984 almost separate
       rows n = 4..9. Says NO where E-412's finer invariant does: at n <= 9 the same rows exactly; at n = 10 it misses 3 of 2 699 NOs. Planted error
       (blocks cut everywhere) caught in 1 068 of 1 068 rows. End-moving links change it in only 215 of 744 cases (n = 7), so it is coarser than E-412's Q.
speculation level: Theorems A, B, C proved here (not yet refereed); tables computed.

**Choice.** (a), the b = c = 0 lemma: it was the only one of the three that could end in a proof for all n without a long run ((b) took 7 min 42 s at K = 3 alone).
The proof goes through a quantity that turned out to be stronger than the lemma, so the lemma is no longer needed for H-010.

## Claim
chi_{p,q} = det(xC^T + C) for the row padded by p free vertices at the source, q at the sink. By E-412 Lemma 1 an interior tilting sequence
preserves every chi_{p,q}. Put **D = chi_10 chi_01 - chi_00 chi_11** and Delta = D / x^(n+1). A *block* is a maximal run of
consecutive relations overlapping in >= 2 arrows. [k] = 1 + x + ... + x^(k-1).
- **Theorem A.** Up to a power of x, Delta(row) = product of Delta(block). An almost separate row has Delta = +-prod [l_i - 1]^2.
- **Theorem B.** If some block of a row is a pair (exactly two relations, overlap m >= 2), no interior tilting sequence makes the row almost separate.
  This contains E-412's Theorem 2 and its computed NOs for pairs with target "almost separate", now at every margin.
- **Theorem C (the assigned lemma).** An almost separate row with a relation of length >= 3 never has b = c = 0, for any n.
  For an isolated pair, b = 0 iff c = 0 iff m = 2 or l1 = l2 = m + 1.

**Not claimed:** H-010 in full. It says the overlap is never *reduced*; for m = 2 that is Theorem B, for m >= 3 Theorem B only forbids overlap <= 1.
**Refuted by:** an interior tilting sequence from a row with a pair block to an almost separate row, or an interior link that changes Delta.

## Evidence
**Theorem A, proof.** Let the row be cut between two blocks: the last relation on the left is s1 -> t1, the next is s2 -> t2, and t1 - s2 <= 1.
Take c = s2, so s1 <= t1 - 1 <= c. Split the vertices into 1..c and c+1..n. A path i -> j with i <= c < j is nonzero iff s1 < i and j < t2 (for
i <= s1 the relation s1 -> t1 kills it, for i > s1 the first relation met is s2 -> t2). So C_12 = u w^T has rank one, u = 1_(s1,c], w = 1_(c,t2-1], and C_21 = 0. With
M = xC^T + C this gives det M = det M_11 det M_22 (1 - x (u^T M_11^-1 u)(w^T M_22^-1 w)), that is

    chi = X_L X_R - x Y_L Y_R,   X_L = det M_11,  Y_L = X_L u^T M_11^-1 u   (the same on the right),

where (X_L, Y_L) depends only on the left part and (X_R, Y_R) only on the right. For pads p, q in {0,1} the 2 x 2 matrix (chi_{p,q}) is therefore
K_L^T diag(1,-x) K_R, and D = -det = x det K_L det K_R. The same holds with either side replaced by a free line, so
D(L|R) D(free|free) = D(L|free) D(free|R). For a free line D = [n+2]^2 - [n+1][n+3] = x^(n+1), so Delta(free) = 1 and Delta(L|R) = Delta(L) Delta(R). Repeat at
every cut between blocks, and note that Delta(block) is a polynomial up to a power of x. For the single relation use the pair formula below at m = 1, where g = (x^a - 1)(x^d - 1):
Delta(l1) Delta(l2) = [l1 - 1]^2 [l2 - 1]^2; l1 = l2 gives Delta(l) = +-[l - 1]^2. (The sign is + in all cases computed, and is not used.) QED

**The pair.** In an isolated pair C differs from the line's Cartan matrix by rank two, so chi is one 4 x 4 determinant in the symbols x^s1, x^(s2-s1), ...,
computed once for ALL lengths, overlaps and pads (`pair`, exact). With a = l1 - m, d = l2 - m (both >= 1), up to a power of x:

    Delta = g(x) g*(x) / (x-1)^4,   g = 1 - x^a - x^d + x^(a+d+1) + x^(a+d+m-1) - x^(a+d+m),   g*(x) = x^(a+d+m) g(1/x),   Delta(1) = (ad - m + 1)^2.

**Theorem B, proof.** Suppose the row reaches an almost separate T. Delta(T) = +-prod [l_i - 1]^2 is a product of cyclotomic polynomials and
Delta(T)(1) != 0. All blocks other than the pair contribute polynomials, so every zero of Delta(pair) is a root of unity and Delta(pair)(1) != 0.
Then all zeros of g are roots of unity. As g(0) = 1 and g has leading coefficient -1 (m >= 2), g* = -g, that is, as multisets of exponents,
{1, m-1, a+d+1, a+d+m-1} = {a, d, a+m, d+m}. The left side contains 1, so a = 1 or d = 1; say a = 1. What remains is {m-1, d+2} = {d, m+1}, so d = m - 1.
But then ad - m + 1 = 0 and Delta(pair)(1) = 0, a contradiction. QED
(The exceptional pairs, e.g. (3,3) at m = 2, (4,5) at m = 3, have only cyclotomic factors; it is the value at 1 that excludes them.)

**Theorem C, proof.** Let b = c = 0, so chi_{p,q} = a + d x^s, s = p + q (here a, d are E-412's coefficients). Then (x-1)a = x chi_00 - chi_10 and (x-1)d = chi_10 - chi_00 are
polynomials, so f = (1-x)a is one, and f(0) = chi(0) = det C = 1. Self-reciprocity of every chi_{p,q} gives d = x^n a(1/x), hence D = -(x-1)^2 ad = x^(n+1) f(x) f(1/x). By Theorem A
f(x) f(1/x) = +-x^(-k) F^2, F = prod [l_i - 1]. So all zeros of f are roots of unity, f is self-reciprocal up to sign, f^2 = +-F^2, and f = F since both are 1 at 0. The coefficient
of x in chi_{0,s}, s large, is that of a = F/(1-x), namely 1 + #{i : l_i >= 3}. But it equals tr(C^-1 C^T), and by the quipu theorem chi is that of a tree, where this is (vertices - edges) = 1.
So no l_i >= 3. QED
*Pairs:* the coefficient of x^p has the factors (x^m - x^2) and x^(a+2) - x^(a+1) + x^a - x^(a+d+1) + x^(d+1) - x; the second vanishes only at a = d = 1. Mirror for c.

**The step I am least sure of:** nothing in the algebra; the cut in Theorem A at the boundary t1 = s2 + 1 (overlap exactly 1) deserves the referee's eye. It is covered by the table.

| check | cases | failures |
|---|---|---|
| Theorem A, every row n = 4..9 (1 576 with >= 2 blocks) | 2 052 | 0 |
| Delta = +-prod [l_i - 1]^2 (sign +), almost separate rows n = 4..9 | 984 | 0 |
| symbolic chi against the real determinant at x = 3, l <= 7, all overlaps, 9 pads | 819 | 0 |
| closed form and Delta(1), pairs l1, l2 <= 10, m >= 2 / of these not excluded | 204 | 0 / **0** |
| interior tilting links keep Delta, n = 5, 6, 7, K = 4 | 649 | 0 |
| Theorem C seen on trees: G^{p,q} (paths attached at u, v) with spectrum depending on p + q only, all trees <= 11 vertices | 20 398 pairs (G; u, v) | only the path with its two ends |

Rows of max overlap >= 2: is the row excluded, and does it share E-412's (finer) Q with an almost separate row?

| n | has a pair block: excluded | only longer blocks: excluded | only longer blocks: not excluded | excluded rows that share Q | not excluded that share Q |
|---|---|---|---|---|---|
| 7 | 32 of 32 | 3 | 8 | 0 | 8 |
| 8 | 123 of 123 | 33 | 40 | 0 | 40 |
| 9 | 436 of 436 | 224 | 160 | 0 | 160 |
| 10 | 1 492 of 1 492 | 1 204 | 569 | 0 | 566 |

**Cells.** All 9 capped cells of E-343/E-367 and bare (8,4)(10,3) are excluded, now at every margin. Eight of the nine have the pair block; (6,4)(8,4)(10,3)+(14,5) is a block of
three and is excluded by its own Delta(1) = 0 (computed on its minimal span; Theorem A covers all margins). (8,5)(10,4)+(13,2) is excluded too: it lowers 3 -> 2 (E-336), but never to <= 1.

## Reproduction
```
timeout 10m .venv/bin/python workshop/rounds/167/maverick_lemma.py pair       # 1 s; "check 7" 5 s, "tree 11" 18 s, "graph 6" 3 s, "lna 8" 6 s
timeout 10m .venv/bin/python workshop/rounds/167/maverick_disc.py glue 9      # 17 s; "pairs 10" 13 s; "census 10" 41 s (5..9: 12 s together)
timeout 10m .venv/bin/python workshop/rounds/167/maverick_disc.py cells "8,4:10,3;8,4:10,3:11,3;8,3:9,3:10,3;6,4:8,4:10,3:14,5;8,5:10,4:13,2"   # 1 s
timeout 10m .venv/bin/python -W ignore workshop/rounds/167/maverick_disc.py links 7 4   # 79 s; "links 6 4" 8 s, "links 5 4" 1 s
```
Outputs: `maverick_disc.out` (all of the above, with the full list of 16 cells).

## Prior record
H-010 asks for "a conserved quantity"; `research/` has none (grep: discriminant, conserved, cospectral, A'Campo, b = c = 0; E-265's "discriminant form" is unrelated).
E-412 has Lemma 1 (used here), Theorem 2 for three pairs, and computed NOs n <= 11, clean cells n <= 14, capped cells margins 1-3. New: Delta, the block product, every pair and
every margin, and Theorem C for all n. Literature was not searched for Delta (UNVERIFIED whether known); the tree case is the Jacobi identity
phi(G-u) phi(G-v) - phi(G) phi(G-u-v) = phi(G - path)^2, a standard fact cited from memory (UNVERIFIED, not used in the proofs).

## Code changed
None in the library. New: `maverick_lemma.py`, `maverick_disc.py`, `maverick_disc.out`.

## Next
- Chair: H-010 stays SUPPORTED, sharpened: "for tilting mutations, proved for every isolated pair of overlap 2, and for overlap m >= 3 down to <= 1; open: m >= 3 to 2..m-1, J != 0 steps".
- Theorist (referee): Theorem A's cut. Then: does Delta decide intermediate overlaps for an isolated pair? A target would need the same g g* from other blocks.
- Maverick/toolsmith: Delta for blocks of three (which are cyclotomic?), and the 569 - 566 = 3 rows at n = 10 where Q is finer.
- Skeptic: does Delta survive the 24 J != 0 steps at n = 8? (E-412 saw Q survive on all 2 312 gate-only links, so yes there; no reason is known.)
