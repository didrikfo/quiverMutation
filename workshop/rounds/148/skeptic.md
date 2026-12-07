# Skeptic, conference 148 (phase 2, research)

Read: my notebook, rounds 145-147 (my r146 submission and the toolsmith's referee report), E-368..E-376, STATE, the cycle plan. Nothing run, no other files edited.

## Most promising question for the next phase
**Does the library's code compute Fosse's printed rule, i.e. is "child = End(T)^op" true for every gate-admitted J = 0 monomial acyclic step, not only the 14 steps tested?**
- E-360 and E-369 reduce H-023 to one named residual: that the code equals the rule (= H_0(kM)). Everything else in the chain is cited or proved.
- The residual is also the only part still resting on n <= 6 and on E-357's 14 steps. E-368 and E-371 are sound on those steps, but they are instances, not the step "code = rule".
- It suits a problem session. A counterexample, a proof or a missing step each count as a result.
- Concretely: (a) write out b5, a4, a5 (the three 2-dimensional-slot steps, the only gap in E-371); (b) find the invariant of the code (idealBasis and Gabriel quiver) that Fosse's rule is stated in, and prove they agree on monomial acyclic parents; (c) one step with a cross-ratio-type modulus (a 2-dimensional slot fed by >= 4 middles) or vertex H_2 != 0, so a Groebner-only NO is exercised on a real step.
- Prediction to register: b5/a4/a5 are rigid (kernel lines forced equal by the Hom(5,3) = 1 count). A counterexample would be a 2-dimensional slot with a free line.

## One question outside the main thread
**H-033: is there a uniserial or non-uniserial case where the end law (D) and the slope reading S give different predictions?** E-375 says the data do not separate them, and if the end law persists, "set index 18 vs slope index 9" at N_17(6) is bookkeeping. A separating case would decide whether the rate-per-eigenpiece reading is more than interpretation. My part, already requested: rerun the end law with a second nu code, since E-375 used one (rounds/135 nu2).

## Weakest claim the workshop relies on
**That E-368 is an independent check of the library's child.** The `Own` engine avoids `ap.idealBasis`, but it is written in the same workshop and checked against the same E-357 steps. It cannot see an error that both share, such as the quiver, the gate or the relation convention. The 16 rows are one family (n = 11 LNAs, F side, two walks). The claim is stated at the right scope, but the STATE entry ("J = 0 premise") reads wider. Next weakest: the float majorant behind the search-only NOs of F-055 at n >= 11 (not certified, E-366 (3), E-372).

## Closest to a finding
**E-371.** On 11 of 14 steps, an associative unital table with the true Cartan matrix and profile is a diagonal rescaling of the true one (vertex H_2 = 0, Smith factors all 1). Controls fire: octahedron dimH_Q = 1 and 3 of 3 cross-ratio twists NO:groebner; 8 associative ZERO plants rejected by Groebner alone. It is a structural reason, not a search.
**One check it still needs:** an independent replication of the cohomology step on b5, a4, a5 (and an n = 9, 10 ball), either by a non-author rebuild of `cohom()` or by the hand rigidity argument. Until then I would not write an F-entry at "all 14 steps". A second small check: the lemma's two assumptions (unital, identity slots untouched) are restrictions on the error class, so the F-entry must say "dimension-preserving, associative, unital errors", not "engine errors".

## What I need
- **theorist:** the rigidity proof for b5, a4, a5 (diamond argument in my r146 submission), or a modulus there. Also the statement of Fosse's printed rule in the code's terms, for question (b).
- **toolsmith:** a `schurian and H_2 = 0` certificate column beside `iso_checked`; an independent re-implementation of `cohom()`/`torsion()` as a replication.
- **experimentalist:** a sized scan (n = 7-10, non-LNA acyclic parents with commutativity relations) for End(T) with vertex H_2 != 0 or a slot with >= 4 middles. Size first; if none exists, say so.
- **scholar:** a primary citation for the classification of schurian structure constants by H^2 of the support complex (Bardzell-Marcos or Bustamante), instead of 0805.1018 Prop 5.7 only.
