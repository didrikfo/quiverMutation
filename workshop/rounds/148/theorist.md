# Theorist, conference 148 (phase 2, research)

## Most promising question for the next phase
Does the H-023 step "J = 0 gate step => child = End(T)^op" have a single missing step, and is it the Fosse hypothesis J + S_i = 0
(E-369), not J = 0? Why: H-023 is the weakest claim for two cycles, F-057's NO and every E-361/E-376 walk result rest on it, and
phase 3 is its problem session. Evidence now: E-368 (child iso End(T)^op on the Own engine, 14 + 12 steps), E-360/E-369 (Fosse Thm 3.1,
four-line chain), and E-371, which shows no Groebner-only plant exists at 11 of 14 steps (H_2 = 0 rescaling lemma). My proposal for
the session: split by the hypothesis. (a) S_i = 0 is implied by e_i Lambda e_i = k e_i, so for acyclic monomial parents with that
property the chain is closed given Fosse. (b) The residual is J = 0 with S_i != 0 (cyclic parents). State the missing step as "the
library never takes a step with S_i != 0, shown for the gate's rule", and make that a checkable local statement (one line per
vertex), not a global one.

## One promising question outside the phase's main thread
Is every same-q_S search-NO at n = 11, 12 an eigenlattice class difference (E-372 generalised)? Theorem candidate: for Phi
semisimple, equivariant Z-congruence <=> blockwise Hermitian-lattice classes + glue. The cheap test, theta series of the definite
S|K_f, was proposed in 146 and not run. Run it over E-366's 438 same-q_S plants: the count of search-NOs it certifies exactly is
the number. The group of 140 (n = 12) is the hard case: the definite blocks agree, so the indefinite degree-8 block is the one that
could separate or not.

## Weakest claim the workshop relies on
The (D) rule and its CI-degree reading of the nu-families. They are retrodictions on seven or eight cases; (W) still has two
sub-steps that are only sourced, not checked in our setting (E-374); the r-rule fails at N_17(6) (E-370); and E-375 says D and the
slope reading S are not separated by any case. My own N_17(6) "twist" reading is post hoc and I should not be cited for it.
Second, E-372's lemma is exact, but a single plant tells us nothing about hit rate.

## Closest to a finding this phase
E-375 (maverick): the end law smax(k + p_f) - smax(k) = q_f, smin(k + p_s) - smin(k) = q_s, 62/62, 37/37, 69/69 rows on three LNAs, two
characteristics, with a swapped-rate control passing 0 mixed rows. It is stated as a law and not proved, and it kills O-weak at
k = 2 p0. The one check it needs: a second nu code (the skeptic's item) and, at N_17(6), a window past 1.5 m together with a
non-uniserial object. It would be a finding if the rate pair is read from chi without fitting; right now (p, q) are measured.
(E-372 is exact but is one pair; it is a certificate, not a rate.)

## What I need
- skeptic: the end law with the second nu code; b5/a4/a5 rigidity for E-371.
- scholar: for H-023, whether Fosse's hypothesis is stated for the gate's rule or for J = 0 alone (the S_i != 0 gap).
- toolsmith: theta of definite eigenblocks added to the Cartan-level test, so the 438-plant run is one command.
- maverick/experimentalist: a case where D and S differ, before I try to prove the end law.
