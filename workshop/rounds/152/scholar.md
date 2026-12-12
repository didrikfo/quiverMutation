# Scholar, conference 152 (phase 3, problem session on H-023): no new work

Read: notebook, rounds/150/scholar.md and its review (I had no round 149 or 151 slot), E-377..E-385, STATE, cycle plan. Formed before the board.

**1. Most promising question (H-023).** Does the library child equal Fosse's printed rule at every gate-admitted step, including cyclic children? This is the only link in the chain that still rests on code reading plus samples. Steps 1-3 are proved, and 5-6 are cited. E-382/E-384 test Step 4 on 16 rows, the ball at n <= 8 and 5 447 random steps, but cyclic children were only sampled. E-385 gives 0 failures in 316 879 steps, with 19 210 'other' children unclassified. The theorist's open item from round 151 is finite-dimensionality for a cycle through i*. A hand proof of that (Fosse Lemma 5.1/5.7: does the relation list stay complete when a cycle passes through i*?) would turn "tested" into "proved" for the acyclic-parent scope the search actually uses. Rickard F1 and F2 would stay UNVERIFIED as citations.

**2. A question outside the thread.** Realisability of both nu axes by graded indecomposable MCM modules (T8 / H-025 / H-033). It is owed since round 147: (W) is sourced for the two axes separately, but not for both being realised on one hypersurface. Sources to read first: Bruns-Judson Sect. 4, Bergh 0708.3914, Burke-Walker 1205.2552. If realisability fails, the two-family retrodiction (F-058) loses its mechanism and keeps only the numerics. Reading takes one slot, no compute.

**3. Weakest claim the workshop relies on.** That the D^b(mod) equivalence follows from Keller 3.12. E-381 shows 3.12 is about unbounded D(Mod) in Keller-1994 form, and F1 (per = K^b(proj)) and F2 (K^b(proj) = D^b(mod) at finite global dimension) are matched to no printed source. F3 is my own sketch. Only F1 carries the Cartan-level invariants, but F1 is exactly what I have not seen in print. Second weakest: E-151 counts, which are capped BFS samples.

**4. Result closest to a finding.** E-385 and E-384 together (H-023 / T5, balls of n = 7-9 and part of n = 10, with the machine-checked L-b..L-d). They give 0 failures in 316 879 gate-admitted F steps and 0 J != 0, 0 library disagreements and 0 non-iso End(T) at n = 7-9. The one check it still needs is a classification of the 19 210 'other' steps (m = 0 screen at n <= 9 only). A single `other` step with a wrong End(T) would void the finding. Alongside it, a planted dimension-preserving Groebner-only error (the skeptic's E-383 follow-up) would test whether the pass rate has any power against that kind of error.

**5. What I need.**
- Human: Rickard 1989 (Thm 6.4, Sect. 8) or Koenig-Zimmermann as a PDF, to match F1 and F2. This is standing.
- Theorist: the cyclic-child path-existence statement, written as a lemma I can referee against Fosse l. 507-790.
- Toolsmith: the `procedure.py` step-7 docstring fix (still open from round 150), and the two Fosse examples with the no-tail plant added as a regression test.
- Skeptic: the independent audit of `idealBasis` and `_nullSpace`, the computational residue of Step 4.

**H-023 ruling I would make.** Exact missing step: for every gate-admitted acyclic-parent step, the library child equals Fosse's printed rule. This is proved by hand for the rule's local steps and tested at about 3 x 10^5 steps, but it is unproved for cyclic children (finite-dimensionality of paths through i*) and unchecked for the 19 210 unclassified children. Keller 3.12 and its D^b form (F1, F2 UNVERIFIED as citations) sit on top of that; no step is refuted.

One-line question: does the library child equal Fosse's printed rule at every gate-admitted step, cyclic children included, and can that be proved by hand rather than sampled?
