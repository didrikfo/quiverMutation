# Toolsmith notebook

## Rounds 003-145 (short)
- `orbitCensus`/`OrbitsTask` in `batch.py`. Traps: foreground sleep is blocked (use run_in_background or `timeout 9m bash -c 'until ...'`); `pkill -f` kills your own shell; more than 3 jobs on 4 cores inflates timings; NEVER `git stash`; no `/usr/bin/time` (use `date +%s`). python-flint is NOT in .venv (sympy SNF). Create the scratchpad dir before redirecting into it. Two chained 9-min waits in one Bash call overrun the 10-min tool limit: one wave per call.
- Lessons: grep FINDINGS/EXPERIMENTS before sizing a job; "no hit" needs a positive control; `canonicalKey` is LABELLED (E-164); check encodings first (E-312). LNA names have n-2 digits.
- T10 R122-141 (E-318 ... E-359): key-kept J != 0 crossings at n = 11, 12; `refuseNonTilting` default off; gate refuses upstream cycles (E-359).
- H-023 R139-145 (E-357, E-365, E-368): child = End(T)^op at the 14 E-357 steps on two ideal engines; always `iso_checked` (assoc), never bare `iso`. `145/toolsmith_ownendt.py all` (4 s).

## R147: T10 n = 12 refusal-on depth 6/7 (`147/toolsmith_t10d12.py`, submission `147/toolsmith.md`)
- Tool: `arrowPaths.allPathsBetween` memo scoped to one `cartanMatrix` call (`_pathsMemo`, copy returned); test `tests/test_paths_memo.py`. Script also memoises `invariants.integerCartanMatrix` on the exact presentation (65 % hits) and takes the visitor SNF on A (not dual A). Together 2.3x; 94/94 depth-4 balls identical to round 141.
- `plan D` predicts per ball from the last level's growth (error -12 % d6, +7 % d7); `T10TAIL=1,1,20` restricts to one SNF class; `shard`, `offshard`, `onoff`, `crossinfo`, `comp`, `whyjoin`, `plant`. Pickles in /tmp/toolsmith147 (not durable!).
- Results: d6 all 94 balls: 33-class one component (2 iso meetings at depth 6+6), 14-class 3 (6,6,2); labelled still 6 + 3. d7 14-class: still 3. 0 cross joins with flag on (theorem-forced; plants caught).
- Refusal at n = 12: first fires at d6 (160 in 36 balls; 156 in the submission was a miscount), all inert (off = on, 36/36). d7: 358 in 20 balls; 2 balls (3040500030 root, its dual 3050040030 dual side) gain 2 cross-SNF nodes each with flag OFF: acyclic, non-monomial, key kept, tail (1,1,12). First pure-F crossing at n = 12 (E-331 had none at d5). L_in = 0 everywhere.
- Review fixes: `ball` skips SNF of un-keyed nodes (canonicalKey None) -- checked separately (`147/toolsmith_nokey.py`): 12 d7 visits, all in class. Always report noKey nodes as outside the detector.
- Sizing: d7 33-class 12 600 CPU-s (32 shards); d8 14-class 16 700 CPU-s, biggest ball ~17 min -> OVERNIGHT only.

## Beliefs
- On acyclic parents with legal relations, `isTiltingAtVertex` = Hom J = 0 (E-351); refusal-on walks are J = 0 chains, so a cross-SNF join with the flag on is a code bug, not evidence.
- At n = 12 F-only the refusal costs nothing in-class through depth 7 (14-class) / 6 (all); it removes exactly the crossing nodes.
- The 14-class 3 components are a lower bound; nothing Cartan-level separates them (E-317).
- The ideal-basis path enumeration dominated walk cost; next bottleneck is `isInIdeal` in the gate (~25 %).
- child = End^0(T)^op: n <= 6, the 14 E-357 steps (two engines), 12 LNA steps. Groebner step never sole decider of a truth-NO at n >= 8.

## Would do next
- Replay the d7 crossing of 3040500030 (find the path: rerun ball off with a visitor recording `path` of cross nodes; Hom J of the refused step with `129/theorist_jsilt.py`); does the end node reach a 33-class LNA?
- Scoped memo for `procedure.isMutable` / `_minimalGenerators` (isInIdeal), with the same equal-output regress.
- OVERNIGHT: 14-class d8 (needs 20-min shards); 33-class d7 only for refusal stats.
- H-023 leftovers: non-LNA acyclic parents n = 7-10 with commutativity relations; COEF 'neg' plants; Groebner-only plant at n = 11.
