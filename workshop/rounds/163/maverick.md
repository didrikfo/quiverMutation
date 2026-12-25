# H-010 need not be retired: for tilting mutations, the Cartan form *with the two unmutated end projectives marked* is preserved, which proves (any length, any margin) that the interior pairs (3,3) and (3,4) at start-gap 1 and (4,3) at start-gap 2 never become almost separate, and settles the 8 capped E-343 cells for tilting sequences of every length k (margin <= 3)

author: maverick · round: 163 (revised after review) · kind: proof + result
thread: T7 · bears on: H-010, F-022, F-024, E-336, E-343, E-367, E-388
scope: tilting mutations only (J = 0 at each step). The T7 harness uses the gate, which also admits J != 0 steps; those are outside every claim here.
       Theorem 2: rows (l,l) at gap 1 (every l >= 3), (3,4) at gap 1, (4,3) at gap 2, no bystanders, targets of overlap <= 1.
       Computed NOs hold for sequences of ANY length but in bounded windows: isolated pairs n <= 11 (overlap exactly 2: n <= 13); clean
       (4,3) cells n <= 14; the 9 cells capped in round 133 with margins 1, 2, 3. NOT covered: all margins for cells with bystanders or
       other shapes; lowering (l,l), l >= 4, to an intermediate overlap 2 .. l - 2; sequences that mutate an end.
power: controls where lowering is true all pass the test (it does not say NO): (8,4)(10,3)(11,3), (8,3)(9,3)(10,3),
       (8,5)(10,4)(13,2). Where NO is true it says NO: all 744 end-moving links at n = 7 (158 at n = 6, 28 at n = 5) change the invariant, and at
       n = 5, 6, 7 every one of the 10, 24, 58 marked classes is a single component (so no NO was missed there).
speculation level: Lemma 1 and Theorem 2 proof (refereed once; step 4 rewritten since); tables computed; the "sharp" conjecture is tested on small cases.

## Response to referee (script `maverick_response.py`, output `maverick_response.out`)
1. **Step 4, every length: done.** The argument now uses the closed form chi - chi_A = (a - a_A)(1 - x^(2+p+q)), exact over Z[x] for every (p, q)
   (my computation, agreeing with yours). The (l,l) collapse cites `doubleMutation` with t the final vertex, for all l. Engine: `[-n,-n]`
   takes the flush (l,l) to the single relation (l), and `[-t,-t]` slides it by one, both tilting at each step, l = 3..7.
2. **J != 0: corrected.** My remark held only at n <= 7. At n = 8, K = 4 I reproduce **24 gate-admitted steps with J != 0, from 4 of 429 rows**
   (030300: 4, 030330: 6, 330300: 6, 330330: 8); none of the 2 312 gate-only links breaks the invariant (observed, not proved). Title, scope
   and the shard sentence now say tilting mutations, and that the harness does not refuse J != 0 steps. On the 9 capped cells and bare
   (8,4)(10,3), margin 1, K = 3, gate only: 0 such steps. *Not done:* K = 4 there, the depth of the shards; K = 3 already takes 7 min 42 s.
3. **Gap wording: done** (title and claim).
4. **Your lead (not required): computed only.** All 78 isolated overlap-2 pairs of span <= 16 have b = c = 0 (mod a prime, 3 points) and are not of
   type A; no almost separate row with a relation of length >= 3 has b = c = 0 for n <= 13 (26 609 rows at n = 13), so no isolated overlap-2
   pair lowers in a window n <= 13. For all n I have no proof.

## Claim
E-343 said the obstruction "is about locality, not a derived invariant", and E-388 parked T7 because a NO had no clean
control. Both change if the derived invariant is taken **relative to the ends**. No plain derived invariant can prove H-010 (the pair
does collapse at an end), but an *interior* sequence is an equivalence that fixes P_1 and P_n, and that is much stronger.
- **Lemma 1.** If an interior tilting sequence joins two rows on a window, then for all p, q >= 0 the rows padded by p free vertices at
  the source and q at the sink are derived equivalent. The Euler form with [P_1], [P_n] marked is also preserved.
- **Theorem 2.** The isolated pairs in *Scope* reach no almost separate row by interior tilting sequences, of any length or margin. For
  (3,3) and (3,4) at gap 1 and (4,3) at gap 2 the overlap is 2, so **H-010 holds for them**: this is the gap-2 argument asked for by round 168.
- **Computed, tilting sequences of every length k.** (a) No isolated pair of overlap >= 2, any shape or offset, has a row of lower overlap with the same marked
  invariant, n <= 11 (461 placements); for overlap exactly 2, n <= 13. (b) None of the clean (4,3) cells does: 0 of 5 390 at n = 13, 0 of 17 738 at n = 14 (E-343's
  own denominators). (c) Same for the 8 capped cells and E-367's, margins 1-3. So the 168 shards need not be run
  *for the question about tilting mutations*. What the harness itself would report is not proved: it does not refuse J != 0 steps.
- **A prediction that came true.** E-336 records that (8,5)(10,4)+(14,2) does not lower (k = 4). The invariant does not forbid it, and it
  does lower, 3 -> 2, at **k = 5**: `[9]` slides the bystander to (13,2), then E-336's `[5,4,5,4]`. That NO was a depth artefact.

**Not claimed:** H-010 for all pairs and all margins, or anything about library steps with J != 0. **Refuted by:** an interior
sequence of tilting mutations whose two rows differ in the invariant (0 of 25, 111, 513 links at n = 5, 6, 7).

## Evidence
**Setting.** Window algebra B, an LNA on vertices 1..n; mutate only at 2..n-1. *Interior in a longer line* means that, in addition, at
least one free unmutated vertex lies beyond 1 and beyond n.

**Lemma 1, proof.** Let B+ be B with a free vertex 0 -> 1 added. Then rad P_0 = P_1, Hom(P_0, X) = 0 and Hom(X, P_0) = Hom(X, P_1) for X
in per B. So maps from X to P_0 factor through P_1, which stays a summand; the approximations at a window vertex, hence
the mutations, are the same in B and B+. If T is the resulting tilting complex over B, P_0 + T is one over B+, and its endomorphism
algebra is End(T) with a new vertex attached by an arrow, without relations, at the vertex of P_1. Dually at n; iterate to get (p, q).
*Ends stay ends:* if End(P_0 + T) is again a line, its new vertex has one neighbour, the vertex of P_1, so P_1 is the end of the
window line. So rows seen by the harness really are padded windows, also when it renumbers the line at an LNA. The classes [P_1], [P_n]
are fixed, so the isometry carries marks to marks. QED

**The invariant.** With basis S_0 = P_0 - P_1, expanding det(xC^T + C) gives chi_{p+1} = (1+x) chi_p - x chi_{p-1}, so
chi_{p,q} = a + b x^p + c x^q + d x^{p+q}: the four polynomials at p, q in {0,1} decide all (p, q) ("Q"; form checked on 132 rows x 16
pads, 0 failures). Finer: the integers E(P_i, Phi^k P_j) for i, j in {1, n} ("moments"). Q is compared modulo a prime at three points, so
a difference is a proof; an equality is only a candidate.

**Theorem 2, proof.** Write A^{p,q} for the padded pair.
1. *It slides.* Interior sequences move each pair by one vertex: (l,l) by the double mutation [-t,-t] (F-013, arXiv:2310.08346 Prop.
   doubleMutation, all l; engine l = 3..7); (4,3) by `040300 -> 004030` via [-6,-7,-7,-4,3]; (3,4) by `034000 -> 003400` via [3,-5,-7,-6,-6]. The displayed ones have
   every step tilting and ends kept. By Lemma 1, A^{p+1,q} ~ A^{p,q+1}: the class of A^{p,q} depends on p + q only.
2. Suppose an interior sequence reaches an almost separate row T; absorb the margin into the window. By Lemma 1, T^{p,q} depends on
   p + q only, up to derived equivalence.
3. If T has a relation of length >= 3, the quipu theorem makes T^{p,q} the quipu whose main string has end arms k_0 + p and k_{r+1} + q,
   k_0, k_{r+1} >= 1, all else fixed, and that quipu is unique. Take N > n. T^{2N,0} has one leaf at distance >= N from the
   nearest branch vertex; T^{N,N} has two. Not isomorphic: contradiction.
4. If T has only 2-arrow relations (or none), T^{p,q} is of type A for all p, q. The pair never is. *(l,l):* by step 1 slide it flush with the
   sink; there `doubleMutation` with t the final vertex leaves the single relation (l) ending at the sink and starting at a vertex >= 2.
   For l >= 3 that is a star with three arms, not type A. *(4,3) and (3,4):* on their minimal span n = 6, exactly over Z[x],
   b = c = 0 (as for type A), a - a_A = x^2 (x+1)/(x-1) and d - d_A = -x^4 (x+1)/(x-1). Hence, for all p, q >= 0,
   chi_{p,q} - chi_A = x^2 (x+1)(1 - x^(2+p+q))/(x-1), never 0. All margins and lengths are paddings of the minimal span, so this
   covers every n. (For (l,l), l = 3..9, the same holds with 1 + x + ... + x^(l-3) for x + 1: a cross-check.) QED

Engine check of Lemma 1 (tilting steps; the referee's samples at n = 8, 9 and the full n = 8 run also give 0 violations):

| n, K | rows | interior links, invariant broken | end-moving links, invariant changed | marked classes / components | same by Q alone |
|---|---|---|---|---|---|
| 5, 4 | 14 | 25, **0** | 28, 28 | 10 / 10 | 5 |
| 6, 4 | 42 | 111, **0** | 158, 158 | 24 / 24 | 10 |
| 7, 4 | 132 | 513, **0** | 744, 744 | 58 / 58 | 24 |
| 8, 4 | 429 | 2 312, **0** | not counted | not counted | - |

(At n = 7, K = 3: 59 components; the missing link, 35000 - 50030, appears at K = 4. Gate-admitted steps with J != 0: 0 at n = 5, 6, 7; 24 at n = 8.)
Rows of max overlap 2 containing (s,4)(s+2,3): how many share Q with an almost separate row.

| n | clean | non-clean, has a (3,3) | non-clean, no (3,3) |
|---|---|---|---|
| 11 | **0** / 481 | 147 / 508 | 0 / 424 |
| 12 | **0** / 1 621 | 459 / 1 871 | 0 / 1 396 |
| 13 | **0** / 5 390 | 1 407 / 6 681 | 0 / 4 490 |
| 14 | **0** / 17 738 | 4 249 / 23 301 | 0 / 14 189 |

This gives E-343's "(3,3) needed" as an obstruction rather than a property of the rule table. Capped cells: 0 matches in all 27 (cell, margin) pairs,
against up to 524 288 targets each; (8,4)(10,3)(11,3) matches exactly one, the single relation (3), at every margin.

## Reproduction
```
timeout 10m .venv/bin/python workshop/rounds/163/maverick_marked.py form                              # 1 s
timeout 10m .venv/bin/python workshop/rounds/163/maverick_marked.py quipu "8,4:10,3;8,4:10,3:11,3;8,3:9,3;8,3:9,3:10,3;5,2:8,4:10,3:12,3;5,2:8,4:10,3:13,5;5,3:8,4:10,3:12,4;5,3:8,4:10,3:14,2;5,3:8,4:10,3:13,4;6,2:8,4:10,3:14,2;6,2:8,4:10,3:14,3;6,4:8,4:10,3:14,5;8,4:10,3:12,2:14,5" 1 3   # 4 min 06 s
timeout 10m .venv/bin/python -W ignore workshop/rounds/163/maverick_link.py soundness 7 4             # 43 s; "6 4" 5 s, "5 4" 1 s
timeout 10m .venv/bin/python -W ignore workshop/rounds/163/maverick_link.py clean 14                  # 24 s
timeout 10m .venv/bin/python -W ignore workshop/rounds/163/maverick_link.py pairs 11                  # 65 s; 6..10 26 s together
timeout 10m .venv/bin/python -W ignore workshop/rounds/163/maverick_link.py route 040300 004030 5     # seconds; also "034000 003400 5" and
#   replay 00504000200 "9/5,4,5,4"
timeout 10m .venv/bin/python -W ignore workshop/rounds/163/maverick_link.py cell "8,5:10,4:13,2;8,5:10,4:14,2" 1   # 5 s
timeout 10m .venv/bin/python -W ignore workshop/rounds/163/maverick_response.py jnz 8 4               # 4 min 17 s
timeout 10m .venv/bin/python -W ignore workshop/rounds/163/maverick_response.py jnz 1 3 "8,4:10,3;5,2:8,4:10,3:12,3;5,2:8,4:10,3:13,5;5,3:8,4:10,3:12,4;5,3:8,4:10,3:14,2;5,3:8,4:10,3:13,4;6,2:8,4:10,3:14,2;6,2:8,4:10,3:14,3;6,4:8,4:10,3:14,5;8,4:10,3:12,2:14,5"   # 7 min 42 s
timeout 10m .venv/bin/python -W ignore workshop/rounds/163/maverick_response.py chi 9                 # 2 s; also "slide 7", "collapse 7", "pair2 16", "bc0 16", "bc0 13 2", seconds each
```
Outputs: `maverick_h010.out` (quipu, form), `maverick_link.out` (the rest), `maverick_response.out`.

## Prior record
H-010 (SUPPORTED, no proof), F-022/F-024 (frozen to 6 mutations), E-343/E-367 (0 of 16 cells, k = 4), E-388 (parked: no clean YES
control). E-343's Coxeter test is the unmarked version; it decides 6 of 40 clean cells where the marked one decides all. Grep of `research/`
(one-point extension, marked, Barot, relative invariant): nothing used this way. Corrects the reading of E-336's (14,2) row.

## Code changed
None in the library. New: `maverick_marked.py`, `maverick_link.py`, `maverick_response.py`. For anyone reusing `lnaMoves.asRelLengths`: it renumbers its
argument in place, so in `localMutationSequences` a vertex after an intermediate LNA is a *position*, not a label (harmless here, see Lemma 1).

## Next
- Chair: H-010 stays SUPPORTED with this part recorded: "proved for tilting mutations, for the isolated pairs (3,3) and (3,4) at gap 1 and
  (4,3) at gap 2, at every length and margin; every isolated pair of overlap >= 2 in windows n <= 11, any number of mutations; open: other
  shapes at all margins, (l,l) with l >= 4 to an intermediate overlap, gate-admitted steps with J != 0."
- Theorist: prove that an almost separate row with a relation of length >= 3 never has b = c = 0 (then all isolated overlap-2 pairs follow).
  Conjecture: interior tilting classes of LNAs = marked classes (sharp at n = 5-7).
- Skeptic: non-author rebuild of Q on the (8,4)(10,3) cells. Toolsmith: marked classes at n = 8 against the engine.
