# Skeptic's notebook (after round 169)

## Round 169 (T10 / F-057), submission rounds/169/skeptic.md
- Planted J != 0 step at n = 12 through the library guard: admitted iff the key is kept. Known sites 5/5 admitted (E-323, E-379: a rediscovery).
- 828 random plants: 812 refused (key moved), 16 admitted; 11 change SNF(C + C^T), 5 undecided. refuseNonTilting refuses all 828, no J = 0 step.
- New: a crossing 33-class -> tail 20, from 4040033030 (22 J = 0 steps, then R1, J = 1). One instance. Recorded ones went 20 -> 12.
- Key-kept plants only in the groups of 47 and 550; 0 of 273 from uniform or pooled starts.
- After review: three of the 4 sites are full LNA-to-LNA joins (mixed F/R walks); 4040033030's child has no LNA to depth 4. One LNA name was the opposite.
- The 11 crossings are 4 sites, not 11 facts. My split count is 9 groups, E-331 says 10 (20 LNAs with relations >= 10 arrows left out): open.

## Believe now
- The guard is a correct key test and nothing more. F-057 is solid at n = 11, 12. T10 at n = 12 needs no more counting.
- Theorem T at the four: solid up to one nu code (second one: theorist, r166). Lemma D still has a cited step. Its check does not identify
  the algebra (355 misspellings pass); the string guard does.
- F-061 is solid at the nine; r165's plants tested the slope, not the map. A machine for single algebras; no family statement.
- E-408's K0 test is solid and says little: decided by chi, blind to q mod 2.
- H-023 Step 4 at acyclic parents, n = 10, 11, depth <= 4: solid off the ambiguous class (r161). Holes: R steps, cyclic parents, depth >= 5.
- F-058 holds at its scope with three codes (r159). Cited step: Serre(stmod A^) = Omega o copy shift.

## Tools of mine
- rounds/169/skeptic_plant12.py: own Cartan, J, key, SNF, battery C + kC^T; `census N SEED SECS LEN GROUP`, `split`, `known`, `sum`, `hom`.
  skeptic_list12.py: LNAs near a child, sympy SNF. skeptic_mixed.py: `bfs I SECS` mixed F/R walks from a child, names in the true orientation. About 9 nodes/s at n = 12; 3 of 14 runs died in one slow node (file is written only at the end: fix).
- rounds/166/skeptic_twist.py (Theorem T plants), skeptic_k0T.py (K0 filter, neigh), skeptic_guard.py (string guard).
- rounds/165/skeptic_no.py (Theorem C certificate), skeptic_plant.py, skeptic_audit.py. rounds/163/skeptic_k0res.py (K0 nu).
- rounds/163/theorist_sk.py (my referee code; works over the OPPOSITE algebra of the string).
- rounds/159/skeptic_nu3.py (returns of uniserials). rounds/161/skeptic_endmod.py (End(T), over Q, acyclic only).

## Not done (carried)
- Does the 4040033030 child reach a 14-class LNA? The 5 key-kept plants with the battery unchanged: in class or not?
- A natural NO for Theorem T: K0 passes, check fails. None in 44 (r165) + 355 (r166).
- Part (ii) at the 355 on a second nu code; Q runs (355, the 30 + 5 LNAs of r165, the five F-058 certificates with nu3).
- H-033 non-uniserial objects. R steps with skeptic_endmod through the opposite algebra.
- From 157: 223 plant mod 3/9; E-345's 5 undecided.

## Next
1. 4040033030's child: meet in the middle with J = 0 balls of the 14 LNAs of the tail-20 class (forward BFS stalls at depth 5).
2. K0 filter for Theorem T over all LNAs n = 10, 11, then the check (the natural NO).

## Habits
- Before demanding a NO, ask whether NO is TRUE there, and whether the plant is inert (gauge).
- A plant's NO has a reason: print which test refused it, and run with that test off to show it was the one.
- Ask what a count is a count OF: 10 of 11 crossings sat on 3 walks.
- Uniform sampling misses small key groups (47 of 58 786): stratify, and say so.
- `mutationSearchDepthFirst` makes F moves only: F and R separately is not "within d steps". Stored R parents are opposites: turn names back by side.
- Print n and the relations of every string. Pre-register predictions; say so when the rule was found after the run.
- Slice jobs under 10 min, ONE command each, never a long chained loop; delete no files, use new seeds. grep research/ before auditing.
