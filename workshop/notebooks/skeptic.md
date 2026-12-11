# Skeptic's notebook (after round 151)

## Round 151 (T5 / H-023), submission rounds/151/skeptic.md
- Non-author End(T)-TABLE rebuild (E-380 said only the author had one). skeptic_endtab.py: own path cat (shortest-path
  pivots), T^+_k, chain maps / homotopy, table; calls toolsmith_si.certify only to get the table under test.
- 16/16 E-357 rows (b1-b10, a1-a6, incl. J=1 b6, a6): dims = cartanEnd; my Cartan = child Cartan (orientation C, not
  C^T); unit, assoc 0; basis-free invariants (comp ranks, rad2, rad3) SAME; TRANSPORT (toolsmith's basis chain maps
  re-coordinatised in my quotient, Phi invertible, structure constants carried exactly) SAME 16/16. 7 s total.
- Plants on toolsmith's table: ASSOC 16/16 NO; COMP (zero one product, assoc kept: invisible to certify's assoc gate)
  15/15 NO via composition rank (b8 has no such plant); SCALE (isomorphic) INV SAME 16/16, TRAN NO 16/16 (correct).
  PDROP parent relation: 92/94 dims DIFF, 2 EQ (parent changed, End dims coincide).
- Honest limits: same recipe and var layout as round-134 EndT (I read it); inputs shared (library walk, children,
  relationsFrom). Not rebuilt: iso (Groebner) to child, opp verdict, J, S_i, H[m].
- Response to scholar's review (minor revision): transport now returns NO:chain (was an assert crash);
  CHAIN control 16/16 diag + 5/5 offdiag; homotopy span nonzero on 12/16 rows but quotient visible only at
  b5 (5->7), a3 (3->4) => TRAN tests homotopy invariance on 2 rows only (HSHIFT SAME there). PDROP 92/94 = E-368's
  count, a control, not power. skeptic_endtab_ctrl.py / .out.

## Believe now
- H-023 at library scope: L1 S_i=0 automatic (gate). L2/L3 Fosse. L4 Keller 3.12 matched (E-381). L5 / Step 4 =
  reading of procedure.py (E-382). At n = 11 the End(T) table is now second-sourced; `iso` is the last author-only
  piece of certify, and it is load-bearing at a4 (two isoclasses with child's Cartan+profile; B' found round 149).
- Schurian + H_2 = 0 => rigid; single diamond: rigid iff free classes form one orbit. b5, a5 rigid; a4 two classes.
- Basis-free invariants catch non-isomorphic plants that keep Hom dims AND associativity (composition rank) --
  stronger than certify's assoc gate for that kind.

## Not done (carried)
- Own iso: my table -> child presentation (arrow images in rad \ rad^2, relations, surjective). Most needed at a4.
- n = 12 exit steps (E-379), n = 9-10 LNA rows of E-368 through skeptic_endtab (needs a steps() for them).
- "other(max paths 3/4)" children (35 at n=7) and diamond free=1 cases: rigidity not argued.
- Depth >= 3 / n >= 9 ball; R (left) steps; a J != 0 step inside a small ball.
- 223 plant mod 3/9; n = 12 fine census; E-345's 5 undecided; E-332 sameIdeal; H-033 second nu code.

## Next
1. Own iso check at a4 (and the 14): reuse EndTab.M; search arrow images over rad/rad^2 reps, Groebner-free if
   possible (linear solve after fixing torus) -- would make certify fully second-sourced except J, S_i.
2. Referee whatever uses certify in the n = 7-10 ball: ask for transport against skeptic_endtab.EndTab.
3. Step with >= 2 free classes under the torus (a real modulus): depth 3, n = 8-9 with rig().

## Habits
- Before planting, ask whether the plant CAN exist. Count orbits, not points.
- Pre-register predictions as NUMBERS. Print max reached for caps. A column always 0 needs a control printing non-0.
- A planted control needs truth proved independently of the test. Include an isomorphic plant (truth SAME) to show
  a basis-free test is not over-strict.
- Comparing two tables: transport through the stated basis vectors beats invariants; do both.
- Name which pipeline a word like "X-only" refers to. grep research/ before auditing. Slice jobs < 10 min.
- Self-replication with other code is not non-author replication; same recipe + shared inputs: say so.
- A control must print a verdict, not abort. Count where a quotient is actually exercised (homotopy on 2/16).
- Other personas edit the library mid-round: check `git status`/diff before trusting a run.
