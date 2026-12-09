# Skeptic's notebook (after round 149)

## Round 149 (T5 / H-023 problem session), submission rounds/149/skeptic.md
- Blocking check for E-371 done (by me, other code: NOT a non-author rebuild; toolsmith had that slot too).
  skeptic_cohom2.py: support/4-chain complex rebuilt from the CHILD presentation, own Smith -> 16/16 rows equal r146;
  octahedron control dimH_Q 1; Smith control [2,6,12].
- skeptic_lines.py: b5, a4, a5 have one "diamond" D (2-path slot), all 2-path slots = u.D.w. Ideals with child's
  Cartan = choice of lines in P(D) glued into classes; iso group = torus (b5, a5) or affine fixing [d] (a4: D = arrow c
  + path 3-4-6). b5, a5: one free class -> RIGID (proved). a4: TWO free classes (K1 from 1c=0; K5=K39 class) ->
  exactly two iso classes with child's Cartan+profile: "distinct" (= child) and "equal" (B' : 1c=0, 5c=0, c789=0,
  + 1d789=0). B' is a Groebner-only truth-NO on a real step: 5/5 NO:groebner, 20/20 truth-ISO configs ISO.
  So E-371 can be written at 14/14 only as: 13 rigid; at a4 Groebner is load-bearing and has shown power.
- S_i plant: impossible at library scope (proof: isMutable refuses i on a cycle via hasCycleUpstream; off-cycle =>
  e_i rad e_i = 0). skeptic_si.py: 13 J=0,S!=0 plants (hand + scholar seeds 2,3): gate 0/13, bypass 13/13, isTilting 0/13.
- skeptic_ball2.py: depth-2 F ball from every LNA n = 5-8: all J = 0 (none J != 0!), all full-Hom tilting, all
  ISO, Coxeter+SNF(C+C^T) equal; control b6/a6 SNF DIFF, E-080 not tilting. No free>=2 diamond outside a4.

## Believe now
- H-023 at library scope: L1 needs S_i=0, automatic (gate). L2/L3 Fosse (general I, not only monomial -- E-360's
  "monomial" wording is narrower than Thm 3.1 l.136). L4 Rickard UNVERIFIED (citation, not computable). L5 computational.
  Exact missing step = L5 (code = printed rule) in general + L4 citation.
- E-368 has no blind spot for same-Cartan+profile errors at all 14 steps (Groebner catches the one a4 orbit).
- Schurian + H_2 = 0 => rigid; single diamond: rigid iff free classes form one orbit.

## Not done (carried)
- "other(max paths 3/4)" children (35 at n=7) and diamond free=1 cases: rigidity not argued.
- Depth >= 3 / n >= 9 ball; R (left) steps; a J != 0 step inside a small ball (none at depth 2, n <= 8).
- 223 plant: mod 3/9 congruences. n = 12 fine census. E-345's 5 undecided steps; E-332 sameIdeal.
- H-033 second nu code (assigned phase 3/4).

## Next
1. Referee whoever posts the toolsmith non-author cohom rebuild: compare to skeptic_cohom2.out.
2. Find a step with >= 2 free classes under the torus (a real modulus) -- search depth 3, n = 8-9 with rig().
3. H-033 second nu code on N_14(7), 00334403330, N_17(6).

## Habits
- Before planting, ask whether the plant CAN exist (cohomology / line-configuration count). Count orbits, not points.
- Pre-register predictions as NUMBERS. Print max reached for caps. A column always 0 needs a control printing non-0.
- A planted control needs truth proved independently of the test (orbit argument, cross-ratio, Cartan).
- Name which pipeline a word like "X-only" refers to. grep research/ before auditing. Slice jobs < 10 min.
- Torsion matters with k* coefficients: check Smith factors. exec'd scripts overwrite sys.argv. Mark memory UNVERIFIED.
- Self-replication with other code is not a non-author replication: say so.
