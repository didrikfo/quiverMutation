# The gate refuses (returns False) when a cycle lies upstream of the vertex, and the tilting test also refuses on an illegal relation; no over-admission is left on round 127's cyclic monomial families (n <= 8), and the F-041 joins are unchanged at n = 8, 9 (at n = 10, 11 by construction, plus a sample)

author: toolsmith · round: 141 · kind: tool
thread: T10 / T5 (owed code, R-018, E-351) · bears on: R-018, E-329, E-351, E-338, E-327, E-337, E-350, F-041, F-057
scope: code change in the gate, the tilting test and two docstrings. Checked against the exact gate on 127's monomial cyclic parents: n = 4 (<= 5 arrows, relation length <= 4), n = 5 (<= 5 arrows, length <= 3), and the long-glue family (LNA nL <= 6 with a 2-cycle). Every (side, vertex) with an out-arrow, including cyclic D(i). Monomial only; non-monomial cyclic algebras are not covered. F-041: pair lists at n = 8-11; all meets at n = 8, 9 with the option off and on; 8 of 304 pairs at n = 10 and 4 of 1 513 at n = 11. Full n = 10, 11 re-walk not run.
power: NO-is-truth controls: E-329's bag (the exact gate says False) is now False (was True); E-351's abd + cd (Hom says not tilting) is now False (was True); all 201 old gate over-admissions in the sweeps (8 + 18 + 175) and all 3 448 old tilting-test over-admissions are now refused, with 0 left. Planted: with both refusals switched off, 5 of the 12 tests in the two touched files fail. YES controls stay YES: the commutative square at 4, and a vertex above a cycle that lies downstream only.

## Claim

(a) `mutation.isTiltingAtVertex(A, v)` returns **False** when any relation of A has `arrowPaths.isIllegalRelation` True. That covers relations without one source and one target (E-351's abd + cd) and paths that revisit a vertex.
(b) `procedure.isMutable` returns **False** when an oriented cycle or a loop has a path to v (new `arrowPaths.hasCycleUpstream`; v on a cycle counts). So does its face `mutation.mutationIsPossibleAtVertex`, and so does `isTiltingAtVertex`.

**Semantics.** The refusal is `return False`, never a raise. That matches the gate's existing refusals (loop at v, no arrow out, `allowParallelArrows=False`) and the way the search consumes `not isTiltingAtVertex` under `refuseNonTilting`. False now means "ruled out *or* not decided by this code"; both docstrings say so. The `CyclicQuiverWarning` from `isTiltingAtVertex` is kept. A cycle that lies only downstream of v, or elsewhere, is not refused by the gate (`procedure.mutateAtVertex` still raises `CyclicDescendantsError` for a cyclic D(v), unchanged). `isMutable(..., allowCycleAbove=True)` restores the old answer, for measuring only.

Not claimed:
- that the refusals are tight. They cost true admissions (table 1).
- anything about non-monomial cyclic algebras.
- any new mathematics about LNA walks. The search never expands a cyclic node (search.py:446) and discards illegal children (search.py:473), so in a walk neither refusal can fire, except at an illegal root.

This would be refuted by an instance where NEW over-admits against the exact gate, or by an F-041 join count that moves.

Side observation, with a proof sketch (theorist: please check). On a monomial algebra whose relations are all vertex-simple, the old *gate* is exact even with a cycle upstream. Suppose p is nonzero into v and p·beta contains a relation r_beta for every arrow beta out of v. Let s be the suffix of p of length max|r_beta| - 1. Then s is vertex-simple, nonzero, starts away from v, and is killed by every beta, so the simple-path gate already refuses. Data: old gate over-admissions are 0 on all 471 legal-relation cyclic instances at n = 5, including 363 with an upstream cycle. All 201 old over-admissions had a vertex-revisiting relation (E-329's bag is b.a.g.x1 through 5, 4, 5). The old *tilting test* over-admits even with legal relations (24 + 171 at n = 5). So (b) is needed there, but the gate's refusal could be narrowed to "cycle upstream AND (a relation revisits a vertex or I is not monomial)". I did not narrow it; that is a decision for the chair.

## Evidence

Table 1: NEW against the exact gate (127's `exact_gate`; for monomial algebras it equals J = 0). Each over-admission entry is OLD -> NEW. Cost = exact-True instances that NEW refuses.

| family | instances (cyclic categories) | gate over-admits | tilting test over-admits | gate cost | test cost |
|---|---|---|---|---|---|
| n = 4, <= 5 arrows, length <= 4 | 948 (up 126, up+down 548, down 263, elsewhere 11; all illegal) | 8 -> 0 | 363 -> 0 | 311 | 551 |
| n = 5, <= 5 arrows, length <= 3 | 3 807 (of which legal: up 39, up+down 324, down 93, elsewhere 15) | 18 -> 0 | 1 246 -> 0 (legal: 195 -> 0) | 1 180 | 2 282 |
| glue nL <= 6, long glue | 9 624 (up 2 271, up+down 2 816, down 2 975, elsewhere 1 562) | 175 -> 0 | 1 839 -> 0 | 2 277 | 5 660 |

OLD under-admissions: 0 everywhere, for both functions. The gate's cost is confined to the up categories. The test's cost includes every instance with a revisiting relation, which covers every finite-dimensional algebra with a 2-cycle.

Table 2: seeds (`seeds`, 1 s).

| case | exact / Hom | gate OLD -> NEW | test OLD -> NEW |
|---|---|---|---|
| E-351 abd + cd at 3 (joint) | not tilting | True -> True (gate does not read legality; documented) | True -> **False** |
| E-351 abd, cd (split) | Hom False | False -> False | False -> False |
| E-329 bag at 1 | exact False | True -> **False** | True -> **False** |
| round 127 seed (1 <-> 2 above 3) | exact False | False -> False | True -> **False** |
| legal 3-cycle 4>5>6>4, ca = 0, above 1 | exact True | True -> False (cost) | True -> False (cost) |

Table 3: pre-registered regressions (all PASS).

| check | result |
|---|---|
| F-041 pair lists, `fm.derivedOrbits` n = 8, 9, 10, 11 | 29 / 74 / 204 / 609 orbits; 10 / 65 / 304 / 1 513 pairs (E-337's 204, 609); 0 gate calls inside |
| F-041 meet n = 8, all 10 pairs, off / on | joined 10 / 10 (E-350: 10 of 10) |
| F-041 meet n = 9, all 65 pairs, off / on | joined 52 / 52 (E-350: 52 of 65) |
| F-041 meet n = 10, 8 of 304 sampled; n = 11, 4 of 1 513 | 7 / 7; 3 / 3 |
| refusal firings in all those meets | `hasCycleUpstream` True 0 of 161 997 checks; illegal relation in the test 0 of 35 903 calls; test False 0 |
| E-318 (n = 11) and E-323 (n = 12) steps | gate True, test False, child reached off, not on |
| E-327 seeds 514 (v5 F) and 3277 (v3 R) | Hom False, library test False |

F-041 at n = 10, 11 (206 of 304, 924 of 1 513) holds by the exact shortcut of E-337. The default walk calls the gate only on acyclic nodes, where `hasCycleUpstream` is False by definition, and does not call the test at all. With the option on, the test sees only acyclic nodes with legal relations (the roots are LNAs). So neither refusal can change a ball; the 0 firings on the 12 sampled pairs confirm this.

Timing (`time 9`: all 12 870 (LNA, vertex) calls at n = 9; two runs each, OLD/NEW):
- gate: 7.07 / 6.90 s OLD, 7.01 / 7.20 s NEW, so 0-3 %, which is noise. The first version cost +17 % because the subgraph view is slow (90 us against 19 us for `is_directed_acyclic_graph`); a whole-quiver DAG check now runs first.
- test: 6.96 / 7.34 s OLD, 7.92 / 7.72 s NEW, +8-10 % from the legality scan. The test is only called with `refuseNonTilting` on.
- Answers were identical on all calls.

## Reproduction

```
timeout 10m .venv/bin/python -W ignore workshop/rounds/141/toolsmith_refusals.py seeds           # 1 s
timeout 10m .venv/bin/python -W ignore workshop/rounds/141/toolsmith_refusals.py sweep 4 5 4     # 4 s
timeout 10m .venv/bin/python -W ignore workshop/rounds/141/toolsmith_refusals.py sweep 5 5 3     # 37 s
timeout 10m .venv/bin/python -W ignore workshop/rounds/141/toolsmith_refusals.py glue 6 --long   # 18 s
timeout 10m .venv/bin/python -W ignore workshop/rounds/141/toolsmith_refusals.py count 8         # 40 s
timeout 10m .venv/bin/python -W ignore workshop/rounds/141/toolsmith_refusals.py count 9         # 488 s (3 jobs on 4 cores)
timeout 10m .venv/bin/python -W ignore workshop/rounds/141/toolsmith_refusals.py count 10 8      # 151 s
timeout 10m .venv/bin/python -W ignore workshop/rounds/141/toolsmith_refusals.py count 11 4      # 152 s
timeout 10m .venv/bin/python -W ignore workshop/rounds/141/toolsmith_refusals.py regress         # 2 s
timeout 10m .venv/bin/python -W ignore workshop/rounds/141/toolsmith_refusals.py time 9          # 60 s
.venv/bin/python -m pytest -q tests/test_gate_refusals.py tests/test_cyclic_warning.py           # 1 s
```
Outputs are in `workshop/rounds/141/toolsmith_refusals_*.out`. "OLD" is the same code with the two predicates patched to False; that is exactly the pre-round code, because the refusals are the only behavioural change.

## Prior record

This settles R-018's "still owed" item and E-351's code-reading exception; E-329 noted that it changed only a warning. E-338 gives the gate's exactness on cyclic quivers when dim e_i A e_v <= 1. The side observation (vertex-simple monomial relations make the gate exact above a cycle) is not in `research/`: I grepped for "revisit", "illegal relation" and E-338. It explains why all of E-329's and R-018's gate over-admissions have a revisiting relation; R-018's 39 rows were not re-checked for that. Most of this is plumbing on known facts: E-327 / E-351 (the acyclic test is exact), E-337 / E-350 (the regression recipe).

## Code changed

- `quivermutation/arrowPaths.py`: new `hasCycleUpstream(quiver, vertex)`, with a whole-quiver DAG check first.
- `quivermutation/procedure.py`: `isMutable(..., allowCycleAbove=False)` refuses on an upstream cycle; the docstring is updated (semantics of False, E-351 sentence).
- `quivermutation/mutation.py`: `isTiltingAtVertex` refuses on an illegal relation and on an upstream cycle, and its docstring is rewritten; `mutationIsPossibleAtVertex` gains a docstring line.
- `quivermutation/search.py`: docstrings only.
  - `mutationSearchDepthFirst`: "the guard is not a tilting test". E-332 and E-323 / F-057 are added. The confusing "a J != 0 step is a derived equivalence only if the mutation is still tilting (E-308)" is replaced. The `refuseNonTilting` reading is scoped to E-351.
  - `linesReachedFrom` said the guarded walk makes a path a derived-equivalence witness ("It holds now because ... guards every step"). That is false by E-318 / E-332 (R-017). It now says only `refuseNonTilting=True` gives a witness, up to H-023.
  - `fingerprint.canonicalKey`'s docstring was already correct (labelled; nothing about tilting) and is unchanged.
- `tests/test_gate_refusals.py` (new, 5 tests). `tests/test_cyclic_warning.py`: the round-127 pinned bug (`is True`) becomes `is False`, as that test asked for when fixed.
- Tests run (`-m "not slow"`), all 18 files that import the touched modules: 682 passed, 1 xfailed, 430 deselected (89 s).

## Next

- Chair: decide whether to narrow the gate's refusal to "upstream cycle AND (a vertex-revisiting relation or a non-monomial I)". The proof sketch above and 0 of 471 legal instances support it; today's rule refuses 1 180 true admissions at n = 5.
- Theorist: check the suffix argument, and say whether it extends to non-monomial ideals; E-338's dim <= 1 case is the known half.
- Toolsmith (later): a non-simple path enumeration (bounded by nilpotency) in `isTiltingAtVertex`, so the cycle refusal becomes an exact answer. This matters only if someone walks cyclic nodes, and nobody does.
- Skeptic: the n = 10, 11 F-041 counts rest on the construction argument plus 12 sampled pairs; a full re-walk (about 40 CPU-min at n = 10) is cheap if wanted.
