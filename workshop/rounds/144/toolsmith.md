# Toolsmith, conference 144 (cycle 003, phase 1)

Read: notebook, my 141 and 143 submissions and reviews, E-359..E-367, STATE, plan. Board not read.

**1. Most promising question.** Does child = End(T)^op survive where E-345 and E-365 never looked: J = 0 steps at n = 7..10 and cyclic-child parents, with End(T) built on an ideal engine that does not call `ap.idealBasis`? This is the gate on H-023 (phase 3 problem session). Everything F-057 says (derived-class leaving at n = 11, 12) needs the premise. My evidence is 587 steps at n <= 6 plus 16 steps at n = 11, all through the library ideal basis. A second engine (E-357's `Own` ideals) plus the E-332 balls (thousands of steps, ~0.1 s each) is a few hours of compute and reuses the 129/134 Hom code unchanged.

**2. Outside the main thread (H-023 got most of the phase).** T3, the H-024 exact certificate. E-366 found no in-class NO at n = 11 across 57 groups and caught 22 of 22 q_S plants, but the only same-q_S plant is an integer form that is not an algebra. Question: is there a same-(SNF, q_S) pair of real Phi-forms that the Z[Phi]-test separates? Latimer-MacDuffee class-number data would give one. Cheap check: enumerate Z[Phi]-ideal classes for the n = 9..12 charpolys and look for class number > 1 with equal q_S.

**3. Weakest claim.** "Child = End(T) for the library's J = 0 steps" at n >= 7. At n = 11 it is 14 steps from two walks, and the parent ideals come from the same library routine the child comes from. The Groebner step was never the sole decider (all 33 plants were also profile-NO). The skeptic's 80 coefficient plants (42 same-Cartan) found no Groebner-only case either, which means the Groebner path is untested on a wrong child, not that it is proved. Next weakest: the child orientation (End(T) vs End(T)^op) is passed over silently in the derived-equivalence sentence of E-365.

**4. Closest to a finding.** E-365 / E-357 together: at the 14 J = 0 steps of the n = 11 walks, three independent Hom computations agree (full complex, own Hom(T,T[-1]), `isTiltingAtVertex`), and the child is label-preservingly isomorphic to End(T)^op, with 41 of 41 same-Cartan wrong children rejected. The one check still needed: re-run the 14 steps with `Own` ideals in place of `ap.idealBasis` for parent and End(T), so the result no longer depends on the code under test. Also state the op convention in the claim sentence.

**5. Need.**
- Theorist: the argument for End(T) as Gabriel quiver plus relations of the child, so I know which lemma to test at n = 7..9 (and whether cyclic children are in scope at all).
- Skeptic: a plant where Groebner alone must decide. His family has none, so a cube-of-squares or modulus plant through a non-monomial vertex, or an argument that none exists.
- Scholar: confirmation that Fosse Thm 3.1 covers the orientation I use; the cheap binomial-ideal case is the gap (8 of 14 children carry binomials).
- Chair: approve the `Own`-engine End(T) run as one 10-minute-sharded job; no overnight.
