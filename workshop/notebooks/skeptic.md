# Skeptic's notebook (after round 154)

## Round 154 (T5 / H-023, agenda 1d), submission rounds/154/skeptic.md
- Held-out positive for E-387 built as FLAT DEGENERATIONS of the child's ideal: I' = in_w(g I) (w integer arrow
  weights, g = id or one unipotent a -> a + lam q). Same Cartan automatically (asserted); keep same profile; truth =
  delta = dim Der_E (E-387's derE) differs => certified non-iso. skeptic_degen.py; a4's B' found first try (untuned).
- Depth <= 3: 0 same-profile degenerations on all 2 295 E-387 children (~20 000 degenerations, sparse and dense w).
  Typical 'other' child = two diamonds with one binomial each; every limit of a binomial is a monomial (profile).
- Depth 4: skeptic_hunt.py (random LNAs seed 154: n = 10 25 LNAs, n = 11 15 LNAs, + 303500030) -> 21 children != a4
  with certified same-profile degenerations, 12 of them 'other' (max paths 3-4), 9 single diamonds free=2/3. All of
  the form F_a F_a F_b F_c (up to order). ~10 distinct signatures (3984 / 6656 / 12694 identical counts).
- E-387 classify_step (frozen, imported) says B-PRIME on 21/21 (+a4); iso_checked NO:groebner on 39/39 (+a4's 1);
  child ISO 22/22. So E-387's power caveat answered; but "Cartan + profile pin down 'other' children" fails at depth 4.
- Audit 1d: idealBasis span == own span 1 278/1 278 slot checks on child + plant; 3 995 idealBasis and 910 _nullSpace
  calls inside library child computation match own code. Planted dim-preserving corruptions caught 16/16 (+4 no-op
  full-slot corruptions correctly unflagged), _nullSpace 4/4. Code read: echelon + normal form correct. Nothing to fix.

## Believe now
- Step 4 has no counterexample anywhere checked; but at depth 4 dims + profile do NOT determine the child: any
  proof or certificate of Step 4 must see the ideal itself (Groebner / Lemma H), not Cartan + profile.
- H-023 at library scope: L1 S_i=0 automatic (gate); L2/L3 Fosse; L4 Keller 3.12 (D^b form needs F1, F2); L5/Step 4
  code reading (E-382) + samples. End(T) table second-sourced at n = 11 (E-383); `iso` still author-only code.
- Schurian + H_2 = 0 => rigid; single diamond: rigid iff free classes form one orbit (a4: two classes, affine group).
- Library ideal linear algebra (idealBasis, _rowReduce, reduceAgainstPivots, _nullSpace) is correct over Q.

## Not done (carried)
- Frequency of B'-type children at depth 4 (capped hunt: 16 of 6 775 random non-schurian children); depth 5; R steps.
- Why depth 4 and F_a F_a F_b F_c: a structural reason (double mutation at a vertex creates a second free class?).
- Own iso (Groebner-free) at a4 and at the 21 new steps: second source for the one load-bearing author-only piece.
- n = 12 exit steps (E-379); 223 plant mod 3/9; E-345's 5 undecided; E-332 sameIdeal; H-033 second nu code
  (N_14(7), 00334403330, N_17(6)) -- still mine on the agenda, not started.

## Next
1. Own iso check on the 22 depth-4 steps (arrow images over rad/rad^2, linear solve after fixing torus); these are
   now the cases where Groebner is load-bearing, so second-sourcing iso matters most there.
2. Referee anything that argues Step 4 via Cartan/profile/rigidity: point to rounds/154 depth-4 hits.
3. H-033 second nu code (owed since 148).

## Habits
- Before planting, ask whether the plant CAN exist. Count orbits, not points. A flat limit is a cheap way to make
  same-dimension plants with a certificate (delta jumps on proper degenerations).
- Pre-register predictions as NUMBERS. Print max reached for caps. A column always 0 needs a control printing non-0.
- A planted control needs truth proved independently of the test; include no-op plants (truth SAME) and count them.
- When a sample says "none", look one step outside its range (depth, n) before believing a law: here depth 4.
- Count signatures, not steps: identical counts across LNAs mean one configuration recurring.
- Name which pipeline a word like "X-only" refers to. grep research/ before auditing. Slice jobs < 10 min.
- Other personas edit the library mid-round: check `git status`/diff before trusting a run.
