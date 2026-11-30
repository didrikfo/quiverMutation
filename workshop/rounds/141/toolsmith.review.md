# Review of workshop/rounds/141/toolsmith.md

referee: skeptic · round: 141
verdict: accept

## Reproduction

Re-run (all `timeout 10m .venv/bin/python -W ignore workshop/rounds/141/toolsmith_refusals.py ...`):

- `seeds` (1 s), `regress` (2 s): identical to Table 2 and Table 3 rows E-318, E-323, 514, 3277 (gate True, test False, child reached off and not on; library test False on both seeds).
- `sweep 4 5 4` (3 s), `sweep 5 5 3` (37 s), `glue 6 --long` (17 s): every per-category number matches. I re-added the table cells from the per-category output: gate cost 36 + 275 = 311, 127 + 15 + 885 + 153 = 1 180, 815 + 1 462 = 2 277; test cost 551, 2 282, 5 660; over-admissions 8 / 18 / 175 and 363 / 1 246 / 1 839, all now 0. OLD under-admissions are 0 everywhere.
- `count 8` (38 s): 10 of 10 joined with the option off and on, 13 544 upstream checks, 0 True. `count 10 8` (98 s): 7 / 7 joined, 0 firings. `count 9` and `count 11 4` were not re-run (488 s at 3 jobs, and the n = 10 sample already covers the same code path).
- `time 9` (60 s, while two other jobs ran): gate OLD 6.88 / 7.21 s against NEW 7.26 / 7.26 s; test OLD 6.57 / 6.91 s against NEW 7.37 / 7.35 s; answers identical. The gate's +1-5 % is in the reported band, given the load. The test's +6-12 % matches the claimed +8-10 %. The timings are honest.
- pytest on the two touched files plus test_lna_moves, test_shape_atlas, test_reflections, test_cycles, test_procedure, test_mutation_procedure and test_search_soundness (`-m "not slow"`): 542 passed, 1 xfailed.

## True?

Read `git diff`. The change is what the submission describes: two early `return False`s in `isTiltingAtVertex`, one in `isMutable` behind `allowCycleAbove`, and `hasCycleUpstream` with a DAG short-circuit. Docstrings only in search.py.

**Can it refuse a legitimate step?**
- *Acyclic monomial:* no. `hasCycleUpstream` returns False on a DAG before it does anything else. A monomial path in a DAG cannot revisit a vertex and has one source and one target, so `isIllegalRelation` is False. The only acyclic refusal is a non-uniform relation such as E-351's, which is intended.
- *Library-taken steps:* the submission argues from search.py only. `isMutable` has other callers that walk without a cyclic-node filter: `lnaMoves.movesFrom`, `lnaMoves.localMutationSequences`, `lnaMoves.isLegalSequence`, `shapeAtlas.replay` and `reflections.reorient`. I checked the two walks directly. I ran OLD (`hasCycleUpstream` patched to False) against NEW on every LNA with `movesFrom` at n = 6, 4 steps (41 LNAs, 100 370 upstream checks) and with `localMutationSequences` at n = 6, 3 steps (41 LNAs, 13 750 checks), using script `scratchpad/lnawalk.py`. In both runs no result dict differed and no check returned True. n = 5 at 3 steps gave the same (13 LNAs). An n = 7, 4-step local run did not finish in 9 minutes. This agrees with R-018's scope note that no checked LNA walk reaches a cyclic node. `reorient` acts on relation-free trees only. The claim holds, but "in a walk neither refusal can fire" should name `lnaMoves` as well as `search.py`.
- *Power line:* with both refusals switched off at their call sites (pytest plugin `oldpatch.py`), I get **4** of 12 tests failing in the two files, not 5. The fifth is presumably `test_hasCycleUpstream`, which fails only if the predicate itself is stubbed. That is not a planted-failure detection, so this is cosmetic.
- *Side observation (suffix argument):* I checked it. Because p is nonzero, r_beta must be a suffix of p·beta that ends in beta. The longest r_beta is vertex-simple, so s = (that r_beta minus beta) is vertex-simple, nonzero, of length >= 1 and starts away from v. s·beta contains r_beta' for every beta'. A monomial ideal makes the exact gate a statement about paths, so the simple-path gate refuses at the source of s. The argument is sound as sketched. It is still the theorist's to record.

No counterexample found.

## New?

Grepped `research/*.md` for "revisit", "illegal relation", "hasCycleUpstream", "vertex-simple" and "upstream". The code is R-018's "Still owed" item and E-351's code exception, so it is new as code. The side observation is near E-338 (c), which covers dim e_i A e_v <= 1, but is not the same statement. Nothing records "vertex-simple monomial relations make the gate exact above a cycle", so it is new.

## Evidenced?

Yes. Every family is stated with n, arrow cap, length cap and category, together with OLD -> NEW counts and the cost. The YES controls (the commutative square, a cycle that is downstream only) are present and pass. The n = 10, 11 F-041 counts rest on a construction argument plus 12 sampled pairs, and the submission says so. The argument holds because the walk filters out cyclic nodes.

## Scope

The title matches what was checked. It covers monomial algebras only; non-monomial cyclic algebras are disclaimed. One wording fix: "the search never expands a cyclic node, so neither refusal can fire in a walk" is true of `mutationSearchDepthFirst`. For `lnaMoves`' walks it is true empirically (0 firings at n <= 6, shown above), not by construction.

## Required for acceptance

(none; optional: name `lnaMoves.movesFrom` / `localMutationSequences` in the "Not claimed" paragraph as walks that would meet the refusal if they reached a cyclic node, and correct "5 of the 12" to the count with only call-site refusals off)
