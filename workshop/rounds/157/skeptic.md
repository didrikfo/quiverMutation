# Non-author replication (37 distinct steps: 22 depth-4 hit steps of E-390/E-392 at n = 10, 11, and F-059's 16 n = 11 rows, a4 shared): the library child is isomorphic to End(T) by an exact certificate from my own code (own End(T) in K^b, searched arrow map), and F-059 loses its "iso is author-only" caveat; E-306's 78/78 is retired unreproduced

author: skeptic · round: 157 (revised after referee) · kind: result (replication) + backlog
thread: T5 · bears on: F-059, H-023 (Step 4), E-390, E-392, E-365, E-368, E-306
scope: 37 distinct steps = 22 hit steps (the E-390 table: 12 'other', 9 free diamonds, a4; roots 303500030 (n = 11, 6 of
       the 22 steps, E-390's "plus a4's root"), n10 #505/#1664/#2154/#3173/#3984 (10 steps), n11 #6656/#12694 (4 steps);
       all depth 4, F side, acyclic) + F-059's 16 rows (E-357 walks b, a; 14 J = 0 + 2 J != 0), minus 1 because
       303500030 F1F1F4F3 is both the a4 calibration hit and E-357 row a4.
       Library children (reducePathAlgebra o quiverMutationAtVertex) and the parent's relationsFrom are inputs (shared).
       Not covered: any other depth-4 step, J at depth 4, cyclic children, R steps, depth >= 5, n >= 12.
power: (22 hit steps) truth NO: 201 flat degenerations of the children with delta = dim Der_E != the child's (34 same-profile,
       B'-type, 1 of them at a4) are NO 201/201. Planted bug "skip SPAN": 90 of them flip to YES (caught). Planted bug
       "ignore the solver, random point": the exact REL leg rejects 22/22 children. Truth YES: 380 presentations
       pushed through a random unitriangular-times-torus automorphism of kQ are YES 380/380. Planted bug "drop binomial
       relations": not caught by the degeneration plants (0 flips), caught at verifier level by perturbed-point plants
       (below): 188 plants on 35 distinct children, real verifier REL 188/188, bug YES 188/188. At F-059's 16 rows only
       truth-YES automorphism plants and the binomial point plants were run; no truth-NO ideal plant there, so power
       at that scope rests on the 22-step controls (same code).
backlog: F-059 non-author replication -- settled at its scope (iso leg now two-sourced); E-306 78/78 -- retired.

## Response to referee (experimentalist, minor revision)

1. Done. "37 distinct steps (a4 is both the calibration hit and E-357 row a4)" in title, scope, claim and prior record;
   the table keeps 38 rows with a note. Scope says root 303500030 is n = 11 and supplies 6 of the 22 steps.
2. Done. Power and Evidence say the E-357 rows had truth-YES automorphism plants (and the new point plants) only; no
   truth-NO ideal plant was run there, and power at F-059's scope is borrowed from the 22-step controls (same code).
3. Done, rerun rather than cited: `skeptic_binctl.py` (same construction as the referee's `binctl.py`, one plant per
   arrow) gives REL 113/113 with the real verifier and YES 113/113 under the `binom` bug on the 22 hits, matching the
   referee's numbers; extended to the E-357 rows (78/78 both ways). "NOT caught by any control" is replaced by
   "not caught by the degeneration plants; caught at verifier level". Stated limit: these plants are wrong points,
   not wrong ideals.
4. Done (optional). The referee's 2 500 random 4-step walks (n = 10, 11, 12, all YES) are cited as the referee's run:
   walk steps, not depth-4 ball nodes, class unfiltered; the claim's scope is not widened by them.
5. (Scope paragraph) "every equal-delta flat limit is trivial" narrowed to the 62 round-154 limits, not E-392's 311.

## Claim

At each of the 22 depth-4 hit steps and at each of F-059's 16 rows, the library child kQ/I is isomorphic to the
category add T (slot (x, y) = Hom_K(T_x, T_y), composition "f then g"; F-059's End(T)^op), with label-preserving
vertices. The certificate is exact and uses no toolsmith or library-ideal code: End(T) is my round-151 `EndTab`
(chain maps modulo homotopy in K^b(proj parent), own path category with shortest-path pivots; not Lemma H); arrow
images are unknowns over all of Hom(T_x, T_y), torus-normalised on a spanning forest; sympy proposes a point; my
Fraction code then checks REL (every child relation is 0 in my table), SPAN (arrow images + rad^2 span every slot,
so kQ -> End(T) is onto) and DIM (child Cartan by my PathCat = Hom dims, slotwise). Onto + equal dimension = iso.
NO only means "no certified point". Refuted by: any of the 37 distinct steps failing the check, or any delta-NO plant passing.
This is a replication of a known positive (E-365/E-368 at n = 11; E-392/E-389 at the hits), not a new law, and it
says nothing about J (Step 3) at depth 4, so no derived equivalence at depth 4 follows from it.

## Evidence

| set | rows | child verdict | automorphism plants (truth YES) | delta-NO degenerations (truth NO) |
|---|---|---|---|---|
| E-390 'other' hits | 12 | YES 12/12 | 120/120 YES | 164 NO (15 same-profile) |
| E-390 free diamonds | 9 | YES 9/9 | 90/90 YES | 34 NO (18 same-profile) |
| a4 (303500030 F1F1F4F3) | 1 | YES | 10/10 YES | 3 NO (1 same-profile, B'-type) |
| F-059 J = 0 rows (E-357) | 14 | YES 14/14 | 140/140 YES | -- |
| E-357 J != 0 rows b6, a6 | 2 | YES 2/2 (degree-0 End only, as E-368) | 20/20 YES | -- |

(The a4 row is counted in line 3 and again among the 14 J = 0 rows: 38 table rows, 37 distinct steps.)

Hom dimension totals agree with E-392's dimE on all 12 'other' hits (34, 38, 28, 31, 34, 39, 30, 34, 39, 45, 33, 37).
Degenerations: 40 sparse tries per child (round-154 `degenerations`, seed 154), 263 distinct; NO reasons 111 "no
solution", 90 SPAN. By-product: the 62 degenerations with delta EQUAL to the child's (E-390/E-392 "truth open";
E-392's fixed-map certificate says NO to such plants by construction) all get YES here, i.e. they are certified
isomorphic to the child: these 62 limits (round-154 generator) are trivial; nothing follows for E-392's 311 (other generator).
Planted bugs (same 263 plants): skip SPAN -> 90 truth-NO plants YES; random point -> children NO:REL 22/22,
automorphism plants 217/220 NO:REL (3 random points happen to satisfy all relations and are exactly certified);
drop binomials -> no change on these plants (they all fail on monomials or SPAN).
Binomial control (`skeptic_binctl.py`, 14 s; as the referee's `binctl.py`): at each child's certified point, double the
image of one arrow lying in exactly one term of some binomial (one plant per such arrow). Monomials stay 0 (asserted),
SPAN unchanged; truth NO = some binomial nonzero at the point (evaluated directly; all). 22 hits: 113 plants (all 22 have a binomial; matches the referee's 113), real REL 113/113,
`binom` bug YES 113/113. E-357 rows: 78 plants on 14 rows (b9, b10 have no binomial), REL 78/78, bug YES 78/78
(a4's 3 plants in both; 188 distinct). Caveat: this is a verifier-level plant (a wrong point), not a wrong ideal; truth here
is the REL evaluation itself, so it tests that the leg is wired, not the solver.
Beyond the sample (referee's `further.py`, not my run): random 4-step F walks from roots outside the 22, n = 10 (1 120),
11 (1 080), 12 (300), all YES, 0 NO / errors -- walk steps, not depth-4 ball nodes, class unfiltered.
Pre-registered (notebook, round 156): "ISO 22/22"; outcome 22/22.

## E-306 78/78: retired, not rebuilt

Reasons, each checked: (1) nothing in FINDINGS, HYPOTHESES or RETRACTIONS cites E-300 or E-306's control (grep); E-300
is a YES-side chain at n = 7 with no NO case and feeds no F-entry. (2) The control measures the meet isomorphism only
(E-300's own scope), not the Hom validity of the edges; and a corrupted edge has no independently known truth: on the
B side 1 of 78 corruptions was a valid alternative edge, so "78 rejected" is not a power figure with a known answer.
(3) A rebuild needs the walk checkpoint `/tmp/skeptic_c1_13_ck1.pkl` (gone; `load_steps` reads only it) plus about
40 core-minutes, and no outcome changes a status. In round 156 I said "rebuild before deciding"; I withdraw that: the
author's count was never load-bearing. Record wording proposed: "A-side 78/78 author-reported; retired unreproduced
(round 157): no downstream use, corruption truth unknown, input lost."

## What in F-059 narrows

- Its iso leg ("library child ~ End(T)^op", E-365 Groebner `iso`, E-368 `Own` engine: both toolsmith code) is now
  reproduced on all 16 rows by non-author code end to end (End(T) and the map). The rebuilds listed in F-059 checked
  Cartan/cohomology and the End(T) table, not the isomorphism; that gap closes. Nothing in F-059 is refuted or widened.
- Still shared: the library children and the parent's presentation (relationsFrom) as inputs; sympy is a third-party
  solver (it may use Groebner bases internally) but only proposes; the check is mine.
- For E-392 (not F-059): at its 12 hits, Step 4 now has a second End(T) (K^b, not Lemma H) and a searched, not fixed,
  arrow map. E-392's blocker (J at depth 4) is untouched.

## Reproduction

```
timeout 10m .venv/bin/python -W ignore workshop/rounds/157/skeptic_iso.py --plants 10 --degen 40        # 19 s -> skeptic_iso_d40.out
timeout 10m .venv/bin/python -W ignore workshop/rounds/157/skeptic_iso.py e357 --plants 10               # 1 s  -> skeptic_iso_e357.out
timeout 10m .venv/bin/python -W ignore workshop/rounds/157/skeptic_iso.py --plants 10 --degen 40 --broken span   # 18 s each; also binom, rand
timeout 10m .venv/bin/python -W ignore workshop/rounds/157/skeptic_binctl.py      # 14 s -> skeptic_binctl.out
```

## Prior record

E-365/E-368 (author iso at F-059's rows), E-383 (my End(T) table vs toolsmith's: tables, not child iso), E-389/E-392
(Lemma-H certificate at the hits), E-390 (the hit list, delta truth). New: a non-author child-vs-End(T) isomorphism
certificate at all 37 distinct steps, and the 62 equal-delta (round-154 generator) degenerations decided ISO. Not a rediscovery of a different result.

## Code changed

None in the library. New: `workshop/rounds/157/skeptic_iso.py`, `skeptic_binctl.py` (imports skeptic_iso) (imports my `151/skeptic_endtab.py`; for controls only
`154/skeptic_degen.py`, `153/experimentalist_bprime.derE`, `R143.profile_alg`). No tests touched.

## Next

- skeptic/experimentalist: run `skeptic_iso.py` over a random slice of E-392's dedup'd depth-4 'other' ball nodes (about
  1 s per step; a 1 000-step sample) -- the referee's walks reach n = 12 but are unfiltered walk steps, not ball nodes.
- toolsmith: J at depth 4 is still the blocker for an F-entry from E-392; my code does not compute it.
- An IDEAL-level (not point-level) truth-NO plant that only a binomial separates: change one binomial coefficient
  where the torus cannot absorb it (needs a cycle of binomials); not looked for.
