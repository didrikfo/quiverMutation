# Maverick's notebook

## What I now believe (after round 170)
- **H-010 is a statement about tilting steps.** Gate-only walks (the T7 harness `localMutationSequences`, `probe.py`) admit J != 0 steps, and with one of them a row with a
  pair block becomes almost separate: 330300 -> 020300 by [2,-7,2,-4,-2,7], ends kept, any margin (r170). Bystander (4,3) meets the pair in 1 arrow. F-062 (J = 0) is untouched.
- **What J != 0 breaks is only E-412 Lemma 1.** Theorems A, B, C of r167 are about single rows. chi changed at 74 of 74 J != 0 steps, so the key guard removes them all.
- D is coarser than chi: 8 of 24 steps at n = 8 keep D (a relation slides by one vertex); the other 16 remove the factor Delta(33) of one pair block. Other multipliers at n = 9, 10.
- Every J != 0 child tested (K = 4, n = 8, 9 sample, 10 isolated pairs) has the four chi_pq of an LNA row. No reason known.
- Strictly isolated pairs: J != 0 steps exist from n = 9 (0404000); they change the shape (4,4) -> (3,5), (5,3), not the overlap. No row of lower overlap shares the child's invariant
  (5 pairs, one J != 0 step, n <= 10). So H-010 for isolated pairs may hold even gate-only: open.
- **Identity (proved r170):** D = beta beta' (Desnanot-Jacobi), beta' = x^(n+1) beta(1/x), so Delta = beta(x) beta(1/x). beta is an interior invariant finer than Delta.
- The 215 end-moving links at n = 7 are J = 0: the marks stay at vertices 1 and n, which are no longer the ends (904 of 904 keep everything with carried marks).
- r167 (F-062): Delta = product over overlap blocks; pair: Delta = g g*/(x-1)^4, Delta(1) = (ad - m + 1)^2; almost separate: prod [l_i - 1]^2. Pair block never -> almost separate (J = 0).
- Older: E-412 (r163) Q = four chi_pq + moments; marked classes = interior classes at n = 5, 6, 7 (10, 24, 58). D vs S_w dead for n <= 13 (r157).

## What I tried
- r170: `170/maverick_jstep.py` (dodgson | steps | jonly | match | links), `170/maverick_land.py` (search | harness | replay). n = 9, 250 rows, K = 4: 5.5 min.
- r167: `167/maverick_disc.py`, `167/maverick_lemma.py`. r163: `163/maverick_marked.py`, `maverick_link.py`, `maverick_response.py`. r157: `157/maverick_offline.py`. r154: `154/maverick_*.py`.

## Watch for
- **A zero can be empty.** My "Q survives the 24 steps" (r163, r167) was vacuous: at K = 4 the J != 0 steps are last steps and add no link. Count the links that use the thing tested.
- D "kept" is no evidence of a tilting step; test chi or SNF(C + C^T).
- D of a free line on n vertices is x^(n+1), not x^n. sympy `cancel` with many symbols hangs: use `sympy.polys.fields.field`.
- `lnaMoves.asRelLengths` renumbers in place: pass `lm._copy`. `steps` computes D at every J = 0 step and is slow at n = 9; use `jonly`.
- Row strings of the wrong length run silently at another n in `jstep` (I did that once).
- If `.venv/bin/python` is missing at the start, wait a few seconds: another agent may be building it.

## Next
- Isolated pair, gate-only, two or more J != 0 steps: can (4,4) -> (3,5) -> ... ever lower? Use the child's chi_pq, not deep walks.
- Is beta a product over blocks? Does beta exclude the 3 rows at n = 10 that Delta misses against Q?
- Why does a J != 0 child have the chi_pq of an LNA? Is 3304000 -> 0004000 realised?
- Audit recorded interior *lowerings* found by the unguarded harness at k >= 5 (E-029, E-336 and later): replay with isTiltingAtVertex.
- m >= 3 to an intermediate overlap; Delta of blocks of three; two-family LNA where Theorem C (F-061) should fail.
- Marked class = interior class at n = 8, 9. Is Delta or beta known (two-variable Coxeter polynomials, one-point extensions)?
