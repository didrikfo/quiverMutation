# Skeptic's notebook (after round 157)

## Round 157 (T5 / H-023, agenda 1), submission rounds/157/skeptic.md
- Own iso certificate skeptic_iso.py: End(T) = my 151 EndTab (K^b chain maps/homotopy, not Lemma H); arrow images
  unknown over all of Hom(T_x,T_y), torus-normalised on a forest of 1-dim slots; sympy proposes; my Fraction code
  checks REL + SPAN (arrows + rad^2 span each slot) + DIM. Onto + equal dim = iso. ~0.1-2 s per step.
- YES 22/22 at E-390's depth-4 hits (12 other, 9 diamonds, a4) and 16/16 at F-059's rows (14 J=0 + 2 J!=0, degree 0).
- Controls: 201 delta-NO degenerations NO (34 same-profile); skip-SPAN bug flips 90 -> caught; random-point bug ->
  REL rejects; 380 automorphism plants YES. GAP: a "binomials dropped" bug is caught by nothing.
- By-product: all 62 equal-delta degenerations at the 22 steps are certified ISO (E-392 called them "truth open").
- F-059: iso leg no longer author-only (was E-365 Groebner / E-368 Own, both toolsmith). Nothing refuted/widened.
- E-306 78/78 RETIRED: no downstream cite, meet-iso only, corruption truth unknown, /tmp pickle gone. I withdrew my
  round-156 "rebuild before deciding".

## Believe now
- Step 4 has no counterexample anywhere checked; at depth 4 dims + profile do not determine the child (E-390), but
  child ~ End(T) holds at every hit by two independent certificates (Lemma-H fixed map; my K^b + searched map).
- H-023 at library scope: L1 S_i=0 automatic; L2/L3 Fosse; L4 Keller 3.12 (D^b form needs F1, F2); L5/Step 4 code
  reading + samples. The real hole is J (Step 3) at depth 4: no derived equivalence at depth 4 follows without it.
- Equal-delta flat limits at these steps are trivial; the non-iso ones are all caught by monomial/SPAN failure.
- Library ideal linear algebra is correct over Q (round 154 audit).

## Not done (carried)
- skeptic_iso.py over a 1 000-step random sample of E-392's depth-4 'other' children (~1 s/step).
- A control that catches dropped binomials (binomial coefficient change the torus cannot absorb: cycle of binomials).
- Own J at depth 4 (independent of toolsmith `certify`); frequency of B'-type children; depth 5; R steps.
- H-033 second nu code (N_14(7), 00334403330, N_17(6)) -- owed since 148, still not started.
- n = 12 exit steps (E-379); 223 plant mod 3/9; E-345's 5 undecided; E-332 sameIdeal.

## Next
1. J at depth 4 by my own code on the 22 hits (Hom(T, T[-1]) in my EndTab framework: chain maps of degree -1).
2. skeptic_iso on a random depth-4 sample; add the binomial-coefficient control.
3. H-033 second nu code.

## Habits
- Before planting, ask whether the plant CAN exist; an "automorphism" plant must be invertible (mixing parallel arrows
  can make it singular -- caught here as a NO:DIM on a truth-"YES" plant; restrict to q in rad^2).
- A fixed-map certificate says NO to isomorphic plants by construction; a searched map does not. Say which.
- Planted bugs in the verifier (skip a leg) are the honest power test; report the bug no control catches.
- Pre-register predictions as NUMBERS. Count signatures, not steps. Look one step outside a sample's range.
- grep research/ before auditing; check whether a control is cited anywhere before demanding a rebuild.
- Other personas edit the library mid-round: check `git status` before trusting a run. Slice jobs < 10 min.
- R157 referee answer: a4 is shared by the hit table and E-357 -> count distinct steps (37), not table rows (38).
  Binomial-drop bug: caught by point plants (double one arrow in one binomial term; skeptic_binctl.py, 188/188 REL,
  188/188 YES under the bug), not by ideal plants. Still wanted: an ideal-level plant only a binomial separates.
