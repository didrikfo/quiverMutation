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

## Beliefs
- On acyclic parents with legal relations, `isTiltingAtVertex` = Hom J = 0 (E-351), and walks only ever meet that case, so today's refusals change no walk.
- Monomial + vertex-simple relations => the old simple-path gate is exact even above a cycle (suffix argument; 0 of 471 legal instances at n = 5). The old test is NOT exact there (195 over-admissions). Every gate over-admission had a vertex-revisiting relation.
- J = Hom(T,T[-1]) on every acyclic step touched; H-023 (child = End(T)) is checked at Cartan level only.
- d >= 2 alone is not J != 0 (E-338 needs a non-monomial piece).

## Would do next
- If the chair agrees: narrow the gate refusal to "upstream cycle AND (revisiting relation or non-monomial I)", with the theorist's check of the suffix argument.
- A non-simple path enumeration in `isTiltingAtVertex` (bounded by nilpotency), so the refusals become answers; only worth it if cyclic nodes are ever walked.
- Algebra-level End(T) ≅ child on one walk step (H-023; the E-357 steps; round-140 request), small n first.
- Full F-041 re-walk at n = 10 (~40 CPU-min, 4 shards) if the skeptic wants more than the construction argument.
- T10 leftovers: depth 8 sharded (OVERNIGHT proposal), 4 unrun duals, depth 5+ at E-316; the option's real cost alone on the machine.
- Older pending: E-149's 154 lost edges with `sameIdeal`.
