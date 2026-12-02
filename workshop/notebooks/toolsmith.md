# Toolsmith notebook

## Rounds 003-139 (short)
- `orbitCensus`/`OrbitsTask` in `batch.py`. Traps: foreground sleep is blocked (use run_in_background or `timeout 9m bash -c 'until ...'`); `pkill -f` kills your own shell; more than 3 jobs on 4 cores inflates timings; NEVER `git stash`; no `/usr/bin/time` (use `date +%s`). python-flint is NOT in .venv (sympy SNF). Create the scratchpad dir before redirecting into it.
- Lessons: grep FINDINGS/EXPERIMENTS before sizing a job; "no hit" needs a positive control; `canonicalKey` is LABELLED (E-164); check encodings first (E-312). LNA names have n-2 digits (`LinearNakayamaAlgebra(9, ...)` takes 7).
- T10 R122-137 (E-318, E-323, E-337, E-341, E-344, E-350): key-kept J != 0 crossings at n = 11, 12; `refuseNonTilting` stays default off (E-350 at n = 9 loses in-class nodes). `137/toolsmith_t10walk.py regress` = E-318/E-323/514/3277 in 2 s.
- R139: Hom check of F-057 (a)'s J = 0 steps; `129/theorist_jsilt.py` is a reusable Hom engine (`build`, `test`).

## R141: owed refusals DONE (`141/toolsmith_refusals.py`, submission `141/toolsmith.md`)
- `procedure.isMutable` (and so `mutationIsPossibleAtVertex`) returns False on a cycle upstream of v (`ap.hasCycleUpstream`, v on a cycle counts); opt-out `allowCycleAbove=True` for measuring only.
- `mutation.isTiltingAtVertex` returns False on any `isIllegalRelation` relation and on an upstream cycle. Refusal = return False, matching the gate's other refusals; the warning is kept.
- Sweeps against 127's exact gate (n = 4, 5, glue nL <= 6 long): old gate over-admits 201, test 3 448; new 0 and 0. Cost: many true admissions refused on cyclic input (1 180 gate at n = 5).
- F-041: 0 firings anywhere. Pair lists n = 8-11 unchanged; meets n = 8 10/10, n = 9 52/65 off and on; n = 10, 11 by construction plus 12 sampled pairs.
- Timing: `hasCycleUpstream` needs the whole-quiver DAG check first. The subgraph view alone cost +17 % per gate call; with the check, noise. The test costs +8-10 % (legality scan).
- Docstrings: `linesReachedFrom` claimed guarded paths are witnesses (false, R-017/E-332), now fixed. `mutationSearchDepthFirst` says "the guard is not a tilting test". `canonicalKey` was fine.

## R143: algebra-level End(T) on E-357's 14 J = 0 steps DONE (`143/toolsmith_endt357.py all`, 3 s; `143/toolsmith.md`)
- Reused 134 theorist `EndT` + `iso` unchanged (import with sys.path for 129, 131, 134). 14/14 ISO, opp NO; 2 J != 0 steps also ISO (J-blind, E-181).
- Added: factorisation profile F(x,y,z) = dim rad_xy.rad_yz (proves NO without Groebner); plant family KILL / IDENT / two-edit incl. DROP, Cartan-filtered by own `Alg`; SWAP = neighbour step's End(T).
- 33 same-Cartan plants on 10 of 14 steps NO; ALL also profile-NO, so Groebner never decides alone at n = 11. b9, b10 thin (Cartan decides); a2, a3 no plant found.
- a4 IDENT plant is truth-ISO by c -> c - b, (3->4) -> 2(3->4): good non-torus ISO control.
- Trap: root LNA has `arrowRels` None; use `procedure.relationsFrom(A)` for parents.

## Beliefs
- On acyclic parents with legal relations, `isTiltingAtVertex` = Hom J = 0 (E-351), and walks only ever meet that case, so today's refusals change no walk.
- Monomial + vertex-simple relations => the old simple-path gate is exact even above a cycle (suffix argument). The old test is NOT exact there.
- child = End^0(T) as algebras: n <= 6 (E-345) and the 16 E-332 walk steps at n = 11 (R143), J = 0 or not. With E-357 tilting, those 14 J = 0 steps are derived equivalences.
- End(T) uses library `ap.idealBasis` on the parent; only dimension-checked against own code.
- d >= 2 alone is not J != 0 (E-338 needs a non-monomial piece).

## Would do next
- End(T) on E-357's `Own` ideal engine (no library ideal basis), then all J = 0 steps of the E-332 balls (size first; thousands of steps, ~0.1 s each).
- A Groebner-only plant at n = 11 (same Cartan AND same profile, not iso): cube of squares with a sign, or modulus; ask the skeptic.
- If the chair agrees: narrow the gate refusal to "upstream cycle AND (revisiting relation or non-monomial I)".
- Non-simple path enumeration in `isTiltingAtVertex`, only if cyclic nodes are ever walked.
- T10 leftovers: depth 8 sharded (OVERNIGHT proposal), 4 unrun duals, depth 5+ at E-316. Older: E-149's 154 lost edges with `sameIdeal`.
