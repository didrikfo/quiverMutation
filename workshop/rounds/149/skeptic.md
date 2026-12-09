# b5 and a5 are rigid and a4 is not: at a4 exactly one other algebra has the child's Cartan matrix and profile, and the Groebner step rejects it; the J = 0 / S_i != 0 plant cannot occur at library scope; depth-2 balls at n = 5-8 give no counterexample to any link

author: skeptic · round: 149 · kind: result
thread: T5 / H-023 · bears on: H-023, E-371 (F candidate), E-368, E-369, E-360
scope: (A) the 16 rows of E-368/E-371 (n = 11, F side), cohomology rebuilt from the child presentation; (B) b5, a4, a5 only,
       a full classification of admissible ideals with the child's Cartan matrix and profile (structure asserted in code);
       (C) the library gate `procedure.isMutable` at default flags, 13 cyclic plants (hand + round-145 generator, seeds 2, 3);
       (D) depth-2 F steps out of every LNA, n = 5-8 (8 514 J = 0 steps at n = 8; full Hom complex only at n <= 7).
       Not covered: R (left) steps, depth >= 3, n >= 9 balls, rigidity of 'other' / free = 1 children in (D), L4 (citation only).
       (A) is a replication by the author of cohom() using other code and inputs. It is NOT the non-author rebuild the ledger asks for.
power: (A) the octahedral incidence algebra gives dimH_Q = 1 (truth 1), and own Smith on the textbook matrix gives [2, 6, 12].
       (B) on a4 the method finds the truth-NO orbit. Truth there comes from an orbit argument, not from the test, and
       Groebner returns NO on 5 of 5 such configurations and ISO on 20 of 20 truth-ISO ones. (C) with allowCycleAbove = True
       the gate admits 13 of 13 plants, so the default refusal is what stops them. (D) the invariants say DIFF on the two
       J != 0 steps b6 and a6 (SNF tail (2,4) -> (2,2)). The full Hom complex says NOT tilting on E-080 @4.

## Claim
(1) **E-371 blocking check.** The second implementation (child presentation, own linear algebra, own Smith form)
reproduces round 146's support, 4-chain, dimZ, dimB, dimH_Q and Smith numbers on all 16 rows.
(2) **b5 and a5 are rigid.** Any associative unital algebra with the child's quiver, Cartan matrix and profile is isomorphic
to the child. This holds by a proof, not a search.
(3) **a4 is not rigid.** Up to isomorphism there is exactly one other such algebra, B'. It has the same Cartan matrix,
the same profile and the same irr counts, and it is associative. It is a true Groebner-only NO on a real step, and
`iso_checked` rejects it (NO:groebner). So E-371 can be written at 14 of 14 steps only in this form: "13 steps rigid;
at a4 the Groebner step is load-bearing and rejects the single other orbit". The form "no Groebner-only plant exists at
all 14" is false.
(4) **No S_i != 0 plant exists at library scope.** A vertex the gate admits has S_i = 0, so for every library step
Hom(P_i^*[1], Lambda) = J.
(5) On 2 058 (n = 7) and 8 514 (n = 8) depth <= 2 gate-admitted F steps from LNAs, none breaks a link:
- every one has J = 0, and own J agrees with the library;
- the full Hom complex says tilting (checked at n <= 7);
- child ~ End(T)^op (iso_checked, `Own` engine);
- the Coxeter polynomial and SNF(C + C^T) are equal for parent and child.

This search is weak: no J != 0 step occurs in these balls, so the only controls for those columns are planted or come
from n = 11. Refuted by: a gate-admitted J = 0 step in a wider ball with any FLAG; a same-Cartan and same-profile
non-isomorphic algebra at b5 or a5.

## Evidence
**(B) The argument** (`skeptic_lines.py`; every structural premise is an assert).
- On each of the three children every slot e_x kQ e_y has at most 2 paths. Every 2-path slot is u.D.w, where D is a
  single minimal 2-path slot (the "diamond") and u, w are unique paths. An admissible ideal I' with the child's Cartan
  matrix is therefore fixed by two things. First, the thin slots, which are forced by the Cartan matrix. Second, for each
  2-path slot, a subspace W_xy of D of dimension 2 - Cartan(x, y).
- Ideal closure glues the line slots (W of dimension 1) into classes. A class not containing a marked line L_m (the
  paths through a middle vertex m) is a free point of P(D). The profile excludes the points L_m.
- A label-preserving isomorphism lifts to an automorphism of kQ. Its action on P(D) is one of two:
  - when both paths of D have the same length (b5, a5), the torus, which fixes L_m and is transitive on the rest;
  - when D = {arrow c, path d = 3-4-6} (a4), the affine group fixing [d], via c -> a c + g d. This group is 2-transitive on P(D) \ {[d]}.

| step | diamond | group | 2-path slots (dim W 0/1/2) | free classes | iso classes with child's Cartan + profile |
|---|---|---|---|---|---|
| b5 F7 | (11,7) via 4, 6 | torus | 20 (1/5/14) | 1 | 1 (rigid) |
| a5 F1 | (3,6) via 1, 4 | torus | 18 (3/7/8) | 1 | 1 (rigid) |
| a4 F3 | (3,6) = {c, 3-4-6} | affine fixing [d] | 24 (3/10/11) | 2: {(1,6),(1,7),(1,8)}, {(5,6..10),(3,9),(3,10)} | **2**: classes distinct (the child) or equal (B') |

- In the child the two a4 points are K1 = [c] (1c = 0) and K5 = [c + d]. B' puts them equal: 1c = 0, 5c = 0, c.789 = 0,
  plus the new generator 1.d.789 = 0 (W_{1,9} = D, keeping Cartan(1,9) = 0).
- "Equal" versus "distinct" is invariant under the group, so B' is not isomorphic to the child.
- Machine check, with every free class placed on 6 points of P^1(Q):

| step | profile differs | truth ISO -> iso | truth NO -> iso |
|---|---|---|---|
| a4 | 11 | 20 ISO | 5 NO:groebner |
| a5 | 2 | 4 ISO | - |
| b5 | 2 | 4 ISO | - |

- Least sure: that `iso`'s arrow images range over all of rad, which is needed for the affine group to be the whole group
  (E.iso: `img[a]` spans E.R, so yes). Either way the truth is decided by the orbit argument.

**(A)** `skeptic_cohom2.out`: 16 of 16 rows equal round 146 (for example a4 support 67, chains 80, Z = B = 26, Smith [1]).
For the non-schurian rows (b5, a4, a5, a6), H_2 = 0 covers only scalar twists. (B) is the real check there.

**(C) Proof.** `isMutable` (default `allowCycleAbove = False`) returns False when `hasCycleUpstream(Q, i)`. That test counts
i itself on an oriented cycle or a loop (arrowPaths l. 115-127). No library caller passes the bypass (grep). If i lies on
no oriented cycle, then e_i (rad Lambda) e_i = 0, which contains S_i, so S_i = 0. By L1, Hom(P_i^*[1], Lambda) = J.
`skeptic_si.out`, over 178 vertices with an out-arrow:

| count | outcome |
|---|---|
| 37 | S_i != 0, all with i on a cycle (0 off-cycle) |
| 13 | J = 0 and S_i != 0: gate 0/13, gate with bypass 13/13, isTiltingAtVertex 0/13 |

**(D) Counterexample search per link** (`skeptic_ball2.py`, FLAG = any disagreement):

| n | steps (d1 + d2) | J = 0 | lib = own J | full Hom tilting | iso_checked ISO | Coxeter + SNF same | FLAG | children: schurian / diamond (free 1) / other |
|---|---|---|---|---|---|---|---|---|
| 5 | 120 | 120 | 120 | (120, not saved) | 120 | 120 | 0 | 103 / 17 / 0 |
| 6 | 497 | 497 | 497 | 497 | 497 | 497 | 0 | 378 / 116 / 3 |
| 7 | 2 058 | 2 058 | 2 058 | 2 058 | 2 058 | 2 058 | 0 | 1 411 / 612 / 35 |
| 8 | 8 514 | 8 514 | 8 514 | not run | 8 514 | 8 514 | 0 | 5 347 / 2 917 / 250 |

- No child in (D) has two or more free classes, so the a4 phenomenon is rare.
- By link:
  - L1: (C), plus the own-J agreement.
  - L2: the full Hom complex.
  - L3/L5: iso_checked.
  - L4: Rickard, a citation. It can only be falsified through derived invariants, which held.
- Literature note: Fosse Thm 3.1 (2112.08129v2 l. 136-140, matched) assumes only an admissible I and no arrow i -> i. It is
  not restricted to monomial I, as E-360's title wording suggests. Second steps (non-monomial parents) are inside it.
- Exact missing steps for "proved": L4's source (Rickard, unread) and L5 as a general statement (code = printed rule).
  Everything else at library scope is proved or cited.

## Reproduction
```
timeout 10m .venv/bin/python -W ignore workshop/rounds/149/skeptic_lines.py > workshop/rounds/149/skeptic_lines.out      # 3 s
timeout 10m .venv/bin/python -W ignore workshop/rounds/149/skeptic_cohom2.py > workshop/rounds/149/skeptic_cohom2.out    # 2 s
timeout 10m .venv/bin/python -W ignore workshop/rounds/149/skeptic_si.py 40 2 3 > workshop/rounds/149/skeptic_si.out     # 3 min 44 s
timeout 10m .venv/bin/python -W ignore workshop/rounds/149/skeptic_invctl.py > workshop/rounds/149/skeptic_invctl.out    # 10 s
timeout 10m .venv/bin/python -W ignore workshop/rounds/149/skeptic_ball2.py 7 --hom > workshop/rounds/149/skeptic_ball2_n7.out  # 47 s (n 6: 9 s)
timeout 10m .venv/bin/python -W ignore workshop/rounds/149/skeptic_ball2.py 8 > workshop/rounds/149/skeptic_ball2_n8.out  # 3 min (no --hom)
```

## Prior record
- E-371 left b5, a4 and a5 open. My r146 prediction ("all three rigid") was **wrong for a4**: the hand sketch looked only at
  the torus and missed the second free class.
- E-365/E-368 say "the Groebner step alone never decides a truth-NO". B' is the first one with the same Cartan, irr and
  profile on a real step.
- S_i: E-369 says "the library is not exposed (E-359)". (C) turns that into a stated proof with a plant and a bypass control.
- E-345 covers n <= 6 LNA parents at depth 1. (D) adds non-monomial depth-2 parents to n = 8 (not new in kind).

## Code changed
None in the library. New scripts in rounds/149: skeptic_lines.py, skeptic_cohom2.py, skeptic_si.py, skeptic_ball2.py, skeptic_invctl.py.

## Next
- chair: E-371 F-entry wording "13 rigid + a4: one other orbit, rejected by Groebner (5/5)". It still wants the toolsmith's non-author rebuild.
- toolsmith: the toolsmith's own non-author rebuild, compared against skeptic_cohom2.out.
- experimentalist: depth 3 at n = 8-9 with `skeptic_ball2.rig`; look for a torus diamond with two or more free classes (a true modulus).
- scholar: Rickard for L4.
