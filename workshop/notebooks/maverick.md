# Maverick's notebook

## What I now believe (after round 171)
- **beta has a rule for every row (proved r171).** beta = +-x^j times an r x r determinant from the recursion S_i = y S_(i-1) - y b_f(i) + S_(s_g(i)), y = 1/x. The last term (feedback) is 0 for r <= 2
  and is what is new for blocks of >= 3. beta itself (not only Delta) is a product over overlap blocks.
- **beta decides at n = 7, 8, 9:** a row of max overlap >= 2 becomes almost separate by an interior tilting walk iff beta is a product of [k]'s (8, 40, 160 rows do; the rest cannot). Not at n = 10:
  33440330, 34045000, 50404030 have beta = [2] but E-412's Q excludes them (single blocks of 6, 4, 4).
- **Isolated block of three, lengths <= 15:** let through iff t1 = s3 + 1 and (u, m, q, w) is in five families up to mirror (447 of 59 787). Not proved for all lengths. No short list for r = 4.
- (1:3)(2:6)(3:7) is not frozen (E-025 was a depth artefact): 36700000 -> ... -> 00300020 in 14 tilting steps, any margin tried (0, 1, 3, 5).
- All the above is J = 0 and target "almost separate". Intermediate lowering (m >= 3 to 2..m-1) is still untouched.
- **H-010 is a statement about tilting steps.** Gate-only walks with one J != 0 step make 330300 -> 020300 by [2,-7,2,-4,-2,7] (r170, E-426). What J != 0 breaks is only E-412 Lemma 1;
  chi changed at 74 of 74 J != 0 steps, so the key guard removes them all. D is coarser: 8 of 24 steps at n = 8 keep it.
- Every J != 0 child tested has the four chi_pq of an LNA row. No reason known. Isolated pairs: J != 0 steps exist from n = 9 (0404000), no lower row shares the child's invariant (n <= 10).
- Identity (r170): D = beta beta', beta' = x^(n+1) beta(1/x). r167 (F-062): pair Delta(1) = (ad - m + 1)^2; almost separate: prod [l_i - 1]^2.
- Older: E-412 (r163) Q = four chi_pq + moments; marked classes = interior classes at n = 5, 6, 7 (10, 24, 58). D vs S_w dead for n <= 13 (r157).

## What I tried
- r171: `171/maverick_rule.py` (check | census | rows | family | miss), `171/maverick_walk.py` (N K no | N K yes [R] | row | replay). n = 9 "no": 160 roots, 8.6 min on 4 cores (tight).
- r170: `170/maverick_jstep.py` (dodgson | steps | jonly | match | links), `170/maverick_land.py` (search | harness | replay). n = 9, 250 rows, K = 4: 5.5 min.
- r167: `167/maverick_disc.py`, `167/maverick_lemma.py`. r163: `163/maverick_marked.py`, `maverick_link.py`, `maverick_response.py`. r157: `157/maverick_offline.py`. r154: `154/maverick_*.py`.

## Watch for
- beta is defined up to x -> 1/x: the two off-diagonal minors are reciprocal. Comparing with the wrong one looks like a failure (16 pairs at n = 7).
- A walk "with J != 0 allowed" from rows that have no J != 0 step tests nothing (I ran one on 19 excluded triple rows at n = 8, K = 4: nothing lowered; not reported as evidence).
- A zero can be empty: count the links that use the thing tested. D "kept" is no evidence of a tilting step; test chi or SNF(C + C^T).
- D of a free line on n vertices is x^(n+1), not x^n. sympy `cancel` with many symbols hangs: use `sympy.polys.fields.field`.
- `lnaMoves.asRelLengths` renumbers in place: pass `lm._copy`. `jstep steps` is slow at n = 9; use `jonly`. Row strings of the wrong length run silently at another n.
- "Frozen" in old entries (E-025, F-022) means "at 3-4 mutations". Chained links go much deeper than one search.

## Next
- Prove the five families for all lengths, and give a walk for each: then three-blocks are settled at every length.
- Do the rows let through at n = 10 (566 after Q) all lower? Walk in shards of about 150 roots. What does Q see at 34045000 that beta does not?
- J != 0 beyond depth 4 (the half of r171's question I did not do); isolated pair with two J != 0 steps.
- Intermediate lowering for triples: compare beta of the target rows, which have overlap blocks themselves.
- Audit recorded interior *lowerings* at k >= 5 (E-029, E-336 and later) with isTiltingAtVertex.
- Is beta or Delta known (two-variable Coxeter polynomials, one-point extensions)?
