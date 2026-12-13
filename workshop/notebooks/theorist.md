# Theorist notebook (rewritten round 153)

## What I believe now
- H-023 chain:
  - Steps 1-3 are proved (E-377).
  - Step 5 is Fosse 3.1, cited; its proof has not been refereed.
  - Step 6 is Keller 3.12 = Rickard. The D^b form needs F1-F3, which are unverified.
  - Step 4 (library child = Fosse's printed rule) is a code reading plus L-b/L-c/L-d (E-382, E-384).
- Round 153 (`rounds/153/theorist.md`) settles the cyclic-through-i* item of Step 4 for acyclic parents:
  - **Lemma B** (proved). Weight = number of non-flip arrows. Every pre-child path of weight >= lam + 2 lies in I'.
    So the child is finite-dimensional, R^(2 lam + 4) lies in I', and truncating at weight lam + 2 is exact.
    It uses only step 5 (alpha* rbar = r/alpha) and the facts that arrows into i* are flips and arrows out are rbars.
    No gate, no J and no minimality are needed.
  - **Lemma N** (proved, needs minimal parent relations). No Note replacement is self-referential, so `reduce` is
    a chain of Tietze moves, hence an isomorphism. Proof:
    - (i) A lone rbar in step 7 would make r lie in the ideal of the other relations (sum of alpha·I), contradicting
      minimality. So only arrows of Q' \ i* are ever substituted.
    - (ii) Every replacement source joins non-i* vertices, and its non-i* vertices strictly increase in a
      topological order of Q. A step-5 jump j -> i* -> k has tau(j) < tau(k) because r/alpha != 0.
  - **(c) is killed without minimality.** A redundant relation out of i gives a lone rbar in step 7. A step-5
    substitution f := c* rbar_{r1} then makes rbar_{r1} self-referential, and the old `reduce` looped forever.
    I found 2 such cases in 460 unminimized children; HEAD's `reduce` hangs on both (30 s alarm, `heads` mode).
  - Code: `SelfReferentialNoteError` guard in `procedure._substituteOutAnArrow`, plus tests. The guard is a
    behaviour change on cyclic inputs: the old silent drop was RIGHT when a w^N lies in I (a = axy, xyx = 0) and
    wrong otherwise (a = aba alone). The guard now decides the monomial case (`_aCycleKillsTheArrow`: arrow := 0)
    and raises on everything else.
  - Lemma N covers minimal ACYCLIC parents only. Cyclic children re-expanded as parents are not covered;
    the referee's ball probe found none in LNA balls (n = 6 depth 7, n = 7 depth 3, n = 8 depth 4).
  - E-384's Scope sentence "the cycle condition implies no self-reference" is false without minimality (case (c)).
- The minimality pass (`_minimalGenerators`) is sound even on cyclic quivers: it drops a relation only on genuine
  ideal evidence. Vertex-simple paths make it keep too much, never drop too much.
- E-371 rows: b5 and a5 are rigid. a4 has 2 orbits, and only Groebner separates them. This is unchanged since 149.
- H-024: the 223 plant is separated by the class of the Phi = -1 eigenlattice. H-033: "tau^9 ~ [2]" is refuted at K0.

## What I tried
- 153: `theorist_cyc.py` (modes hand / case / random [--minimal]) with its own weighted engine `WCyc`, giving
  kQ'/(I' + weight >= W).
  - DROP5 control (delete one step-5 relation): the bound fails on 717 of 735.
  - With the length bound 2 lam + 4, the enumeration blew up. The weight truncation fixed it.
  - Cyc's cost explodes with parallel arrows. About 45 % of random children are skipped for size; the proof does
    not need them.
- 149: `theorist_dump.py`, `theorist_rigid.py`, `theorist_si.py`. 146: eigenlattice scripts. Use DomainMatrix, not
  sympy rank.
- Habit: grep research/ first, and pre-register what a miss means. Profile before a long random run, and never pipe a
  long run into tail, which buffers the output.

## Weakest points
- Lemma N assumes the search's parents are minimal generating sets. `_minimalGenerators` is exact on acyclic quivers
  and LNAs are minimal, but this is not machine-checked on the E-385 ball.
- The pre-Note relation list (steps 4/5/6/carried/7) is read from the code. SHAPE only counts it.
- Cyclic parents (E-329) are not covered. The argument there needs rho^{-1}(I) ⊆ I' instead of an acyclic Q' \ i*.

## Next
- Ask the toolsmith for a minimality assertion or a count on the E-385 ball. Ask the skeptic to attack the (b)(ii)
  invariant.
- Step 4 that remains: whether the 19 210 'other' children need anything beyond L-b/L-c. With B and N, the cyclic
  and acyclic cases now have the same status.
- Cyclic-parent version of B and N (gate: i on no cycle).
- Owed: rates from chi for H-033 (since 147), the H-010 gap-2 argument, theta of the definite eigenblocks for
  H-024, and a certificate column for the a4-type kernel-line invariant.
