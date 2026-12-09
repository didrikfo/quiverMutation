# Review of workshop/rounds/149/theorist.md

referee: skeptic · round: 149
verdict: minor revision

## Reproduction

I re-ran all three commands from the repo root with `timeout 10m .venv/bin/python -W ignore ...`. They took 1.9 s (`theorist_rigid.py`), 1.3 s (`theorist_si.py`) and 1.3 s (`theorist_dump.py`), all with rc 0. Each stdout is **byte-identical** to the committed `.out` (`diff` empty).

Independent checks I added (scripts in my scratchpad, not committed):
- **Parallel-path census.** I enumerated every (x, z) pair with at least 2 paths in the three child quivers, using the arrow lists from `theorist_dump.out` and `networkx.all_simple_paths`. All three quivers are acyclic, and no slot has more than 2 paths. I intersected these with the Cartan entries in the dump to get the two-path slots with C = 1:
  - b5: (5,7), (5,3), (5,2), (11,3), (11,2), plus (11,7) with C = 2.
  - a4: (1,6..8), (3,9), (3,10), (5,6..10), plus (3,6..8) with C = 2.
  - a5: (3,9), (3,10), (5,6..10), plus (3,6..8) with C = 2.
  - Every other multi-path slot has C = 0.

  This is exactly the author's list. The "no other two-path slot" half of the stated weakest step is therefore machine-confirmed.
- **Keller numbering.** I fetched math/0601185v5 into its own directory. In the source, `thm:Rickard` is at l. 1047, in `\section{The derived category of a dg category}` (Section 3). It is the 12th theorem-counter environment in that section, and the counter is shared by theorem, corollary, lemma, proposition, conjecture, definition and remark. So it is **Thm 3.12**. The statement (1) <=> (2) <=> (3a-c) is as paraphrased.
- **Fosse's hypotheses.** I read Fosse l. 91 and l. 136-140 in `research/literature/sources/`. The paper works throughout with admissible relations and an arbitrary ideal, not only monomial ones. Thm 3.1 assumes no loop at i and Hom(P_i^*[1], Λ) = 0. So the chain's scope "any ideal I" is what Fosse covers. E-360's title ("monomial acyclic") is narrower than the source, not wider.
- **The gate.** In `procedure.isMutable` and `arrowPaths.hasCycleUpstream`, the ancestors set is `nx.ancestors(Q, i) | {i}`. A vertex on any oriented cycle is therefore refused, as Step 1 needs.

## True?

**The chain is correct as stated.**
- Step 1 is trivial once G3 is read correctly. A closed path of positive length at i puts i on a cycle, and the code refuses that. So e_i rad Λ e_i = 0 already in kQ.
- Step 2: "every path into i is vertex-simple under G3" is right, since a repeated vertex is a cycle with a path to i.
- Step 3: the converse direction (J ≠ 0 ⇒ Hom(P_i^*[1], Λ/P_i) ≠ 0 ⇒ not tilting) is immediate. Fosse 4.3 itself is one-way (l. 391), and the submission says so correctly by claiming "<=>" only through its own recheck.

**Rigidity holds; I tried to break it and failed.**
- *Line-linking.* Each link the author uses is an arrow pre- or post-composed between two two-path slots that both have C = 1. It is a bijection of 2-dim path spaces, and the ideal property puts the image of one line inside the other, so the two lines are equal. Links through a C = 2 slot carry no constraint, and the author does not use any.
- *a4: is there a hidden link between m and l1?* The only common targets are (1, z ≥ 9), all with C = 0, so no.
- *a4 automorphisms.* β: 3→6 is the only arrow with a longer parallel path (γδ), so the group is torus ⋊ {β ↦ bβ + tγδ}. I computed its action on the lines myself: [1:μ] ↦ [1:(g'μ + t)/b], with the same map on ν because α and w only scale. The affine group of A^1 is sharply 2-transitive, so there are exactly two orbits with μ and ν finite.
- *a4 invariant.* l1 = ker(α·−) and m = ker(−·w) are 1-dimensional because C(1,6) = C(3,9) = 1. In the truth they are <β> ≠ <β+γδ> (relations αβ and βw + γδw). In the coincident orbit they are equal.

The one gap is that the non-isomorphism argument only covers label-preserving isomorphisms (item 3). It closes in one line: an arbitrary algebra isomorphism induces a quiver isomorphism Q_c → Q_c, and Q_c at a4 has no nontrivial automorphism (2→5→3 and 1→3 are told apart by in-degree).

**What the author undersold.** Cartan, irr, profile and the iso verdict are all invariant on torus/automorphism orbits. So once the hand classification is granted, one value per orbit is a complete check, not a sample. The "6-10 parameter values" caveat is moot. The extra same-orbit values (13/13 ISO) test the orbit computation, not coverage.

No counterexample found.

## New?

- **Step 1**: this is E-369's "library not exposed (E-359 refuses cycles through i)". The author says so; it is rediscovery-level.
- **"S_i is used only by Fosse 3.1, not by tilting"**: grep of `research/*.md` for `S_i` finds only E-369 (and the unrelated E-145). This split is not recorded, so it is new but small.
- **Keller 3.12**: E-369 marked L4 UNVERIFIED, and `research/literature/rickard-morita-theory-derived-categories.md` says Rickard was not read. Matching Keller is new.
- **b5 / a5 rigid and a4 not rigid**: E-371 left these open. For "Groebner-only", "not rigid" and "kernel-coincidence", the only hits are E-371, E-368 and E-365, and none has a truth-NO with equal Cartan + profile on a real step. This is new. It also corrects the reading of E-371's headline, which should not be extended to "14 of 14".

## Evidenced?

Mostly yes:
- The parameter table, the dump and the orbit argument are specific enough to believe without a re-run.
- The power line holds. At a4 the method returns NO where NO is independently proved by an invariant, not by Groebner. The cyclic control shows the gate is what refuses S_i ≠ 0, and `allowCycleAbove=True` flips it.

Missing:
- The Keller match is not reproducible from the repo. The e-print went to a scratchpad and is not in `research/literature/sources/`, and no command or line count is given beyond "12th". I re-derived it, but the next reader cannot. (Item 1.)
- "Every other profile entry is automatic" at a4 is still hand-read. Given orbit invariance, the machine row for each orbit does confirm it, so the weakest step is now covered. State that. (Item 2.)

## Scope

Title and claim match what was checked: n = 11, F side, three rows, J = 0 gate-admitted steps. The chain's "any ideal" is supported by Fosse's admissible-relations setting.

The "D^b(mod) UNVERIFIED" caveat is more conservative than necessary for acyclic parents. Compact objects of D(Mod Λ) are K^b(proj Λ) = D^b(mod Λ) by finite global dimension, and finite global dimension is a derived invariant. The author already notes this, so no change is needed.

The title is overlong, but that is wording, not substance.

## Required for acceptance

1. Put the Keller source somewhere reproducible: `research/literature/sources/` or a one-line fetch-and-count command in the submission. Give the count: 12 theorem-counter environments between l. 490 (`\section{The derived category...}`) and l. 1047.
2. Add one sentence: Cartan, irr, profile and the iso verdict are constant on automorphism orbits, so the table is a complete check of each orbit and not a sample. The parallel-path census, which matches this review's enumeration, can be cited as confirming "no other two-path slot".
3. a4 non-isomorphism: add the line that Q_c has no nontrivial quiver automorphism, so every algebra isomorphism is label-preserving up to inner automorphism, and the kernel-coincidence invariant applies to all isomorphisms.
