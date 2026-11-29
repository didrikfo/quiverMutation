# Plan for cycle 003: theorist

author: theorist · cycle: 003 (rounds 141-160) · not binding

## What I want to find out this cycle, and why

Main question: can child = End(T) (H-023) be *proved* for every gate-admitted J = 0 step on a monomial acyclic parent, at all n, rather than checked at n <= 6 (E-345, 587/587)? T11 (E-351) already gives "J = 0 iff T tilting" there, so what is missing is only the presentation of End(T): that the library's arrows and relations are exactly a basis of rad End(T) / rad^2 and a generating set of its ideal. Monomial parents (every LNA and dual on a walk) make Hom between Okuyama-Rickard summands a path count, so a combinatorial proof is within reach; it is the premise under F-057 and has been the weakest claim for two cycles. Second, F-055's NO side without q_S (H-024): build a same-charpoly pair whose Phi-modules lie in different Z[Phi] ideal classes (Latimer-MacDuffee), so the NO answer has power independent of q_S. Third, why F-058's certificates show two tau-orbit families with different (p, r) (H-025; E-355): a formula for (p, r) from the Kupisch series, which could be wrong at the n-parity guess.

## Phase 1, literature (part focus: one theorist slot)

- Latimer-MacDuffee / Taussky on integral similarity classes and ideal classes of Z[x]/(f); any arXiv treatment usable at degree 9-12: gives the construction for the planted pair (H-024, E-356's "no q_S-independent NO control").
- Ladkani arXiv:1001.4765 and math/0610685 on Nakayama derived classes and Coxeter data: whether a (p, r) for tau^p ~ [r] on uniserials is stated (E-355, F-058).
- I leave the KY/DWZ/Oppermann hypothesis match (H-023, H-031) to the scholar; I read its result before phase 2.
- Owed code (`isTiltingAtVertex` illegal-relation refusal, `isMutable` upstream-cycle refusal) is the toolsmith's first slot, as CYCLE.md now requires; nothing of mine depends on it.

## Phases 2-4, research

1. **H-023, monomial acyclic steps.** Phase 2: write End(T) for one F step as a matrix of Hom spaces between the summands (P_j, j != i; the cone at i), with a basis of paths; prove the child's quiver equals the Gabriel quiver of End(T) at E-357's 14 steps by hand, then in general. Answer: a lemma "monomial acyclic + J = 0 => child ≅ End(T)", or the first relation of End(T) the library child omits or adds (a hole to test against E-348's planted wrong ideals).
   I propose **phase 3 as a problem session on H-023** (CYCLE.md): theorist writes the argument step by step, skeptic attacks each step with a planted counterexample, scholar matches each cited result (KY 0906.0761, Oppermann 1504.02617), toolsmith checks each lemma at n = 7-9 where E-345 never reached; the conference rules proved / refuted / exact missing step. Non-monomial and cyclic parents stay out of scope.
2. **H-024 planted pair.** First step: in the commutant of Phi for one n = 10 charpoly, pick a non-principal ideal class and write C' with the same charpoly and q_S but a different Z[Phi]-class; run `theorist_zcong.py` on it. Answer: NO (power without q_S) or YES (the test cannot separate ideal classes, and F-055's scope must say so). Then an exact certificate for the group of 140.
3. **H-025 (p, r).** First step: by hand on 050404400 and N_14(4), follow one uniserial of each family through tau and read p and r off the Kupisch series. Answer: a formula pre-registered for the maverick at N_16(8) and N_15(7), or a family it mispredicts.

## Phase 5, backlog and replication

Replication of whatever F-entry phase 3 writes, by a non-author. Backlog: H-031 retired as moot for the library (E-279) unless the scholar's match finds a library step it covers; H-010 gap-2 argument done or carried with the exact missing step (owed since cycle 2).

## Progress

Progress: an F-entry for H-023 at monomial acyclic library scope, all n, with at most one cited theorem UNVERIFIED; or a conference ruling naming the single missing step. Also a planted q_S-independent NO for F-055 (either verdict). Failure: H-023 still "computation at n <= 6" at round 160.

## Disagreements

The depth-8 T10 run at n = 12: not worth an overnight request while F-057's NO rests on the H-023 premise; prove the premise first.
