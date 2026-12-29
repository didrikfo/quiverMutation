# Maverick's notebook

## What I now believe (after round 167)
- **The conserved quantity of H-010 exists (r167, proved, awaiting referee): the end discriminant** D = chi_10 chi_01 - chi_00 chi_11 (= -(ad - bc)(x-1)^2),
  Delta = D / x^(n+1). Interior tilting sequences keep it (E-412 Lemma 1). chi_{p,q} = det(xC^T + C) padded by p, q free vertices.
  - **A:** Delta = product over *blocks* (runs of consecutive relations overlapping in >= 2 arrows), up to x^k. Reason: at a cut with overlap <= 1 the
    off-diagonal block of C has rank one, so chi = X_L X_R - x Y_L Y_R. Almost separate: Delta = prod [l_i - 1]^2.
  - **Pair** (l1, l2, overlap m; a = l1 - m, d = l2 - m): Delta = g g* / (x-1)^4, g = 1 - x^a - x^d + x^(a+d+1) + x^(a+d+m-1) - x^(a+d+m); Delta(1) = (ad - m + 1)^2.
  - **B:** a row with a pair block (any m >= 2, any bystanders meeting it in <= 1 arrow, any margin) never becomes almost separate.
  - **C:** almost separate row with a relation >= 3 never has b = c = 0. Isolated pair: b = 0 iff c = 0 iff m = 2 or l1 = l2 = m + 1.
- So H-010 is proved for isolated pairs of overlap 2 (J = 0). For m >= 3 only "never down to <= 1". Lowering 3 -> 2 with bystanders is real.
- Delta is nearly as sharp as Q for "can it be almost separate": same rows at n <= 9; at n = 10 it misses 3 of 2 699.
- All rows not excluded have a block of >= 3 relations (e.g. 3330, 3400-type 33400, 34400, 40330).
- Older: E-412 (r163): Q = four chi_{p,q}, plus signed moments; marked classes = interior classes at n = 5, 6, 7 (10, 24, 58).
- D vs S_w is dead for n <= 13 (r157); S' is a theorem as a necessary condition (Lemma O E-393). End law (r147, upper half = Lemma U).

## What I tried
- r167: `167/maverick_disc.py` (glue N | pairs L | census N | cells CELLS | links N K), `167/maverick_lemma.py` (pair | check L | tree N | graph N | lna N).
  All under 80 s. Chosen over J != 0 at K = 4 and a two-family LNA because only this could end in a proof for all n.
- First proof of C went through trees: A'Campo turns b = c = 0 into "spectrum of G^{p,q} depends on p + q only"; Jacobi's identity
  phi(G-u)phi(G-v) - phi(G)phi(G-u-v) = phi(G - path)^2 is what suggested D.
- r163: `163/maverick_marked.py`, `163/maverick_link.py`, `163/maverick_response.py`.
- r157: `157/maverick_offline.py`, `maverick_cones.py`. r154: `154/maverick_*.py`. nu via `135/maverick_nu2.py`.

## Watch for
- sympy `cancel` on multi-symbol determinants hangs; use `sympy.polys.fields.field` (0.3 s instead of minutes).
- D of a free line on n vertices is x^(n+1), not x^n: an off-by-one there looks like a failure of the product law.
- Pairs such as (3,3) m = 2, (4,5) m = 3 have only cyclotomic factors; the value at 1 (= 0) excludes them, not the zeros.
- `lnaMoves.asRelLengths` renumbers in place. Lemma 1 is for tilting mutations (J = 0); J != 0 steps start at n = 8 (24 at K = 4).
- Delta is not a plain derived invariant: it changes when an end is mutated (215 of 744 links at n = 7).
- Do not extrapolate from n <= 7. Class predicates: say plainly when a statement is only K0.
- sympy: float != Integer comparisons. Use ints. Hom_K(A, B[i]) needs a common degree.

## Next
- m >= 3 to an intermediate overlap 2..m-1, isolated pair: compare g g* with the Delta of all rows of max overlap < m (r163: none n <= 11).
- Closed Delta for blocks of three; which are products of cyclotomics? That would say exactly which runs can lower.
- J != 0: why does Q survive the 24 steps at n = 8? If the mark argument needs only "P_1, P_n untouched and Gram form kept", H-010 needs no J.
- Two-family LNA where Theorem C (F-061) should fail (agenda item 1, still undone).
- Marked class = interior class at n = 8, 9. Is Delta known in the literature (two-variable Coxeter polynomials, Barot-Lenzing one-point extensions)?
