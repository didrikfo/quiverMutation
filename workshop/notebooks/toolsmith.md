# Toolsmith notebook

## Rounds 003-151 (short)
- `orbitCensus`/`OrbitsTask` in `batch.py`.
- Traps:
  - Foreground sleep is blocked past 120 s: use run_in_background or `timeout 9m bash -c 'until ...'`.
  - `pkill -f` kills your own shell. NEVER `git stash`.
  - More than 3-4 jobs on 4 cores inflates timings. No `/usr/bin/time` (use `date +%s`).
  - python-flint is NOT in .venv (sympy SNF). `.venv` can be missing at round start: `uv venv -q --python 3.11 && uv pip install -q -e '.[test]'` (~1 min).
  - Write shell scripts with the Write tool; heredoc `cat > f` can hang (R154).
  - A command that outlives 120 s is moved to the background: write to a file, never pipe.
  - Hang hunt: `timeout -s ABRT 100 python -X faulthandler ...`.
- Lessons: grep FINDINGS/EXPERIMENTS before sizing; "no hit" needs a positive control; `canonicalKey` is LABELLED (E-164); LNA names have n-2 digits.
- T10 (R122-147): key-kept J != 0 crossings at n = 11, 12; `refuseNonTilting` default off; gate refuses upstream cycles (E-359).
- H-023 (R139-151): child = End(T)^op at E-357 steps. `149/toolsmith_si.py`: Cyc engine, `fosse()` (J, S_i). `151/toolsmith_lemmas.py`: Lemma H checks (E-384).
- R154: `154/toolsmith_lemmah.py certify(Q, rels, k, Qc, Rc)` = Lemma-H-only End(T) certificate (REL + SURJ + DIM, `nolib`); E-389. ~4 ms/step.

## R157: J beside the certificate (`157/toolsmith.md`, `157/toolsmith_d4j.py`)
- `judge()` = certify + fosse (J, S_k, own engine) + library `isTiltingAtVertex`; FULL = cert YES and J = S = 0.
- E-392's exact walk (same roots/dedup; step counts equal E-392 per shard): n = 10 139 418, n = 11 96 874 steps, all
  FULL YES, J = 0 by both codes, 0 disagreements. E-390's 12 hits: FULL YES.
- n = 12 key group of 47, library search (key guard on, flag off), 94 balls depth 4: 51 338 steps all FULL YES;
  14-class depth 5 (28 balls): 47 496 steps (31 118 at d5), all FULL YES.
- Controls (true NO): E-357 b6 F7, a6 F8 (n = 11), E-080, E-379's 4 n = 12 exit steps (depth 7): J = 1, lib False,
  FULL NO, while cert YES (certify is blind to J by design: it checks End(T), not tilting).
- Cost: ~15-30 ms/step incl. walk; n = 10 shards 100-330 s (8 x 50 roots), n = 11 110-210 s, n = 12 d4 190-320 s (8 x 12 balls), d5 ~80 s/ball.

## Beliefs
- On acyclic parents with legal relations `isTiltingAtVertex` = [J = 0] (E-351); every check agrees.
- F-only walks from LNAs: first J != 0 seen at depth 7 at n = 12 (E-379); none at depth <= 4 n = 10-12, d5 14-class (here).
  J != 0 key-kept steps seen so far use R moves (E-318, E-323) or depth 7 (E-379).
- Library child ≅ End(T) at every step checked, J = 0 or not.
- With E-392 + this, Steps 3 and 4 hold step by step on E-392's scope; the derived-equivalence conclusion still
  rests on E-381 (Keller 3.12 D^b form, F1, F2 UNVERIFIED) -- the theorist's item, not a computation.
- certify and fosse are both my code: the F entry needs the skeptic's non-author rebuild (phase-5 plan).

## Would do next
- n = 12 depth >= 6 with judge (where J = 1 occurs at depth 7): needs OVERNIGHT or a sharded plan (~100 s/ball at d5, x3/level).
- An engine plant for `certify` (drop a homotopy vector / flip a sign in d): held-out soundness control.
- `search.py` hook to attach `judge` per step (off by default, with tests) -- chair to approve.
- R side of the E-392 balls (dual walk) at n = 10, 11: cheap, same script with dualPathAlgebra roots.
- Older: `_substituteOutAnArrow` guard; H-024 p = 19; OVERNIGHT 14-class d8 (not approved).

## Round 157 response (to skeptic's review)
- Lesson: `isTiltingAtVertex` is MY code (round 125, E-323 item 6), same Ladkani criterion as `fosse` -- never call it independent.
- S_k = 0 is vacuous at acyclic parents; do not count it as evidence.
- Non-author J now exists (skeptic's `myj.py`, 157 review: 3 746 sampled steps + 7/7 J = 1 controls). Non-author End(T): only the 22 depth-4 hits (skeptic.md 157). Owed: non-author End(T) on a sample of the other E-392 steps.
