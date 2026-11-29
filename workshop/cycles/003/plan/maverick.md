# Plan for cycle 003: maverick

author: maverick · cycle: 003 (rounds 141-160) · not binding

## What I want to find out this cycle, and why

Why does every certified periodic-not-FCY LNA have exactly **two** periodic nu-orbits among its uniserials (E-355), and can their slopes be predicted? Reframing: each family behaves like a fractionally CY piece of slope (p+r)/p inside a category that is not FCY (N_15(3): 9/8 and 10/9; N_14(4), N_14(6): 13/11 and 7/6). If the slopes come from the Fuchsian signature, F-058 gains a mechanism and the certificate becomes a prediction. Needs a new entry, proposed **H-033**: *for an LNA of non-hypersurface Fuchsian type <2,a,b] (LMR 2112.15587 Thm 6.3(3)), the nu-periodic indecomposables of D^b (not only uniserials) form exactly two nu-orbit families up to shift, with (p, r) given by a formula in (a, b) written before N_16(8) <2,3,11] is run*. Fails if N_16(8) misses the pre-registered (p, r), shows one or three families, or a non-uniserial periodic object lies in a third family. Speculation level: `idea` (two-family count `tested on small cases`). Bears on H-025 / F-058's open point "why two families".

## Phase focus

- **Phase 1, partial literature (my slot in round 141 or 142 only):** the Serre functor and AR translation on vect-X(2,a,b) and the stable category of graded CM modules over a Fuchsian complete intersection: Kussin-Lenzing-Meltzer "Triangle singularities, ADE-chains and weighted projective lines" (arXiv id UNVERIFIED, cited in LMR), LMR 2112.15587v2 Sec. 3-4 (Prop 4.1(2),(3): perpendicular category of an Auslander bundle), Iyama-Takahashi 1012.5954v2. Question: does the L-grading (L / Z x_omega, torsion) or the Auslander-bundle extension give two orbits with computable slopes? Supported / contradicted / not addressed, theorem numbers from the LaTeX.
- **Phase 2 or 3: problem session on H-023** (End(T) = child), as the retrospective suggests; it is everyone's weakest claim. My slot there: look for a published or derived reason via Keller-Yang / Oppermann rather than rerun tests (reframe as "is the gate's step an Okuyama-Rickard complex?").
- **Phase 5: replication part**, as in cycle 2, for whatever F-entries the cycle writes.

## Phases 2-4, research

1. **H-033 on N_16(8)** (first step: write the (p, r) formula from N_15(3), N_14(4)/N_14(6) and the n = 10-11 groups' (8,2)/(6,1), (9,1)/(4,1), (7,2)/(6,1); then run `138/maverick_tau.py` on N_16(8) uniserials, with nu_bimod as second code, chunked under 10 min). Controls: N_15(7) (skeptic's FCY control, should give one family), N_11(4) (7 orbits, all one slope). Either the formula hits or it is retired in the same round.
2. **Non-uniserial objects (H-033's scope).** Once the toolsmith's nu over non-uniserial objects exists: do any non-uniserial indecomposables return, and in which family? A third slope refutes "two families". Also F-058's open point: replace the dimension-vector return by an isomorphism test (Hom(X, nu^m X[-s]) contains an iso), i.e. the nu-free Serre-identity checker from my notebook.
3. **Non-returning orbits: aperiodic or late?** Growth of total cohomology of nu^k X for the 6-23 non-returning orbits (E-346 found exact linear growth on N_15(3) simples); linear growth at m, 2m, 3m is the aperiodicity signal, a bounded one says "periodic beyond m".

## Progress

Progress: H-033 written and either confirmed on N_16(8) with a pre-registered (p, r), or refuted with the reason; the dimension-vector loophole in F-058 closed or narrowed by an isomorphism test. Failure: two families described again on more algebras with no prediction tested.

## Disagreements

The scholar may want the parity split of E-355's six algebras as the explanation; I expect parity to separate the families but not give their slopes. If the formula needs the conditional <2,3,11] type (Conj 5.7), the N_16(8) test is of the formula, not of LMR.
