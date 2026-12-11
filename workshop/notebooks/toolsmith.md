# Toolsmith notebook

## Rounds 003-147 (short)
- `orbitCensus`/`OrbitsTask` in `batch.py`. Traps: foreground sleep is blocked (use run_in_background or `timeout 9m bash -c 'until ...'`); `pkill -f` kills your own shell; more than 3 jobs on 4 cores inflates timings; NEVER `git stash`; no `/usr/bin/time` (use `date +%s`). python-flint is NOT in .venv (sympy SNF). Create the scratchpad dir before redirecting into it. A command that outlives 120 s is moved to the background: write to a file, never pipe. To find a hang: `timeout -s ABRT 100 python -X faulthandler ... > file`.
- Lessons: grep FINDINGS/EXPERIMENTS before sizing a job; "no hit" needs a positive control; `canonicalKey` is LABELLED (E-164); check encodings first (E-312). LNA names have n-2 digits.
- T10 R122-147 (E-318 ... E-376): key-kept J != 0 crossings at n = 11, 12; `refuseNonTilting` default off; the gate refuses upstream cycles (E-359). `allPathsBetween` memo (2.3x).
- H-023 R139-145 (E-357, E-365, E-368): child = End(T)^op at the 14 E-357 steps; `145/toolsmith_ownendt.py all`.

## R149 (E-379): exit replay, S_i, certificate
- `149/toolsmith_exit.py` find/replay: the n = 12 depth-7 exit step has J = 1 (silting, not tilting).
- `149/toolsmith_si.py`: `Cyc` own engine (cycles allowed, truncation N), `fosse(A, i)` gives J and S_i, `certify(A, k, child)`. S_i = 0 on all library steps.

## R151: E-382 lemmas machine-checked + docstring fix (`151/toolsmith.md`)
- Docstring: `procedure.py` step 7 now says Fosse's eps_r ARE the tails (l. 165), and tails have no composite under the D(i) refusal. Tests in `tests/test_procedure.py`: `..._docstring_matches_the_code_...` (no-tail monkeypatch loses both printed relations) and `..._tails_are_carried_arrows_only[5,6]` (wraps `_inOldQuiver`).
- `151/toolsmith_lemmas.py hand|e357|ball n|random NR [--seed=S]`, using the Cyc engine. It checks:
  - ROW: phi: rbar_r s -> ((r/alpha) s)_alpha is a bijection e_k L' e_x -> K_x, and is sound on I'.
  - COL: psi onto the cokernel.
  - LD: certificate for `reduce` (own Note map f, f(I_pre) in I_post, equal dims).
  - LC: appends r.gamma and alpha.rho, then requires the same arrows and the same ideal.
  - Arrow tags are rebuilt from the `_Arrows` key contract, with an assertion.
- Results: all YES on 11 928 acyclic-child steps (E-357 16, ball n = 5-8 11 189, random 721, hand 2), including 9 J > 0 steps. 0 composites in row tails. LC applies at 55 % of steps. 159 cyclic children (random) are LD-certified iso, 149 of them outside L-d's scope (endpoint on a cycle). A self-referential Note replacement never occurred.
- Power: every plant says NO. Response to maverick's review: plants are now tagged by whether a dimension-only check would also say NO. Only the same-Cartan sign plants (377, +1 048 at seeds 7/1/2/3) give element-level power for Lemma H; LD-sign is map-level; drop/false/LD-drop change dims, LC-plant changes arrows; ROW-notail = ROW-drop step for step. Lesson: tag each plant with what a weaker check would say, before claiming power.
- Seeds 7, 1, 2, 3 (400 draws each): all YES, 879 more cyclic children iso, 0 self-references, cyclic skip rate 1.9 % overall.
- Timing: ball n = 8 takes 72 s; random 300 takes 15 s (truncation capped at 12 and 3000 paths, else skipped).

## Beliefs
- On acyclic parents with legal relations, `isTiltingAtVertex` = Hom J = 0 (E-351). S_i = 0 on all library steps.
- The library's i*-row/col is Lemma H's kernel/cokernel at every step checked, J = 0 or not. Lemma H needs only G3. End^0(T) ~ child on J != 0 steps too.
- L-d's substitution is a plain Tietze move (any quiver) when the replacement avoids its arrow, and E-382's cycle condition implies that. Only finite-dimensionality is open for cyclic children. (Revised R151 after review: not a new hypothesis.)
- Every SNF-changing key-kept step seen so far is J != 0 silting.
- The 14-class 3 components are a lower bound (E-317).

## Would do next
- A guard in `procedure._substituteOutAnArrow`: raise if the replacement contains the arrow. Add a regress on E-357, the ball and the random steps (cheap).
- The non-author End(T)-table rebuild (STATE request, still owed).
- Lemma H for cyclic children: paths that return through i* need the flip/rbar reading.
- Ball depth 3 or n = 9 with `toolsmith_lemmas.py` (plan first; n = 8 depth 2 took 72 s).
- Older items: does the n = 12 exit end node join a 33-class LNA? A memo for `isInIdeal` in the gate. OVERNIGHT 14-class d8 (not approved).
