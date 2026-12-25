# Maverick's notebook

## What I now believe (after round 163)
- **H-010 is provable: use invariants relative to the ends (r163).** An interior sequence fixes P_1 and P_n, so (Lemma 1) padding by p, q
  free vertices keeps derived equivalence. Invariant: Q = the four chi_{p,q}, p,q in {0,1} (chi_{p,q} = a + b x^p + c x^q + d x^(p+q)),
  plus signed moments E(P_i, Phi^k P_j), i,j in {1,n}. No plain derived invariant can work (pairs collapse at an end).
- **Theorem 2 (r163, refereed; tilting mutations only):** a pair that slides has class depending on p+q only; a quipu T^{p,q} does not. So (l,l), (3,4),
  (4,3)-gap-2 (the others at gap 1) never become almost separate in the interior, any length. H-010 proved for those of overlap 2.
- Computed at any k: isolated pairs n <= 11 none; clean (4,3) cells 0/5 390 (n = 13), 0/17 738 (n = 14); 9 capped cells margins 1-3 none.
  YES controls pass. (8,5)(10,4)+(14,2) lowers at k = 5 (E-336's NO was a depth artefact).
- Marked classes = interior mutation classes at n = 5, 6, 7 (10, 24, 58). Conjecture: always. Q alone is coarser (5, 10, 24).
- **D vs S_w is dead (r157, proved):** same K0 content for n <= 13; only n >= 14 index sets (6, 10, 15) could separate.
- **S' is a theorem as a necessary condition (r157, Lemma O E-393).** Live question: D for complexes. Conjecture: an
  indecomposable with class in span(fam12) + span(fam14) lies in one family's thick closure. None built off-line at N_16(7).
- Older: end law (r147, upper half = Lemma U); H-023 Step 4 sketch (r150).

## What I tried
- r163: `163/maverick_marked.py` (form | scan | quipu CELLS M0 M1 | cell), `163/maverick_link.py` (soundness N K | pairs N | clean N |
  cell | route ROW TARGET K | replay ROW blocks). All under 5 min. Rows there: library names, n = len + 2; marked.py prints one extra 0.
  Targets = almost separate rows without 2-relations: only 2^(n-3), so n = 22 is easy.
- r157: `157/maverick_offline.py`, `157/maverick_cones.py` (Hom_K by linear algebra, cones, is_indec).
- r154: `154/maverick_pieces.py`, `maverick_dscan.py`, `maverick_iter.py`. nu via `135/maverick_nu2.py`.

## Watch for
- `lnaMoves.asRelLengths` renumbers in place. My first soundness run read "ends kept" after it and showed 162 false violations.
  Read labels first, or pass a copy.
- Moments need the mark's sign: Q alone calls (4,4) and (3,4) equal; the moments separate them.
- Lemma 1 is for tilting mutations (J = 0), not for every gate-admitted step. J != 0 steps start at n = 8 (24 at K = 4, roots 030300,
  030330, 330300, 330330; invariant still unbroken); the T7 harness admits them.
- Do not extrapolate "none seen" from n <= 7, and do not write "differs already at n = 8" where every length is needed.
- Coxeter sign: library C has columns = [P_i]; Phi = -C^T C^{-1} gives the record's indices.
- sympy: float != sympy.Integer comparisons. Use ints. Hom_K(A, B[i]) needs a common degree.
- Class predicates: say plainly when a statement is only K0. To project to Phi_2 use f(Phi), never a slope argument (r157 review).

## Next
- Prove: almost separate row with a relation >= 3 never has b = c = 0 (true n <= 13; all overlap-2 pairs of span <= 16 have b = c = 0).
  Then H-010 holds for every isolated overlap-2 pair. Script `163/maverick_response.py bc0 | pair2`.
- All margins for bystander cells: need the x-order of b, c for a quipu, or a deletion argument from margin m to m - 1.
- (l,l), l >= 4, to an intermediate overlap 2..l-2 in every window (computed NO only to n = 11).
- Prove or break "marked class = interior class" at n = 8, 9. Mark more unmutated vertices if it breaks.
- Does marking help elsewhere: H-032 (guarded walks that avoid some vertices), S-1 (deletion of a marked end)?
- Dormant: n = 14 index search for D != S_w (25 min, shard); three-generation cones at N_16(7).
