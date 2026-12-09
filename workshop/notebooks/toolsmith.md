# Toolsmith notebook

## Rounds 003-147 (short)
- `orbitCensus`/`OrbitsTask` in `batch.py`. Traps: foreground sleep is blocked (use run_in_background or `timeout 9m bash -c 'until ...'`); `pkill -f` kills your own shell; more than 3 jobs on 4 cores inflates timings; NEVER `git stash`; no `/usr/bin/time` (use `date +%s`). python-flint is NOT in .venv (sympy SNF). Create the scratchpad dir before redirecting into it. One 9-min wait per Bash call. `| tail` buffers: background jobs need `python -u` and a file.
- Lessons: grep FINDINGS/EXPERIMENTS before sizing a job; "no hit" needs a positive control; `canonicalKey` is LABELLED (E-164); check encodings first (E-312). LNA names have n-2 digits.
- T10 R122-147 (E-318 ... E-376): key-kept J != 0 crossings at n = 11, 12; `refuseNonTilting` default off; gate refuses upstream cycles (E-359). R147: `allPathsBetween` memo per `cartanMatrix` call (2.3x); n = 12 group of 47 refusal-on: 33-class one component d6, 14-class 3 (6,6,2) to d7; flag off leaves class at d7.
- H-023 R139-145 (E-357, E-365, E-368): child = End(T)^op at the 14 E-357 steps on two ideal engines; always `iso_checked` (assoc). `145/toolsmith_ownendt.py all` (4 s).

## R149: exit replay + S_i + certificate (`149/toolsmith.md`)
- `149/toolsmith_exit.py find NAME SIDE 7` (343 s, flag off, records path of every cross node into `toolsmith_exit_paths.jsonl`, committed) + `replay` (3 s; theorist_jsilt.test on every step, S_i, certify at the exit).
- Result: all 4 cross nodes (3040500030 root: F4 F1 F3 F5 F1 F3 F9, F4 F1 F1 F5 F3 F1 F9; 3050040030 dual: F12 F9 F12 F8 F10 F12 F4, F12 F9 F10 F8 F12 F10 F4) exit at step 7 with J = 1 = H[-1], silting not tilting, End^0 ~ child; steps 1-6 tilting. -> second F-057 mechanism instance at n = 12, NOT an H-023 hole. End node SNF tail (1,1,12) = the 33-class's; derived membership NOT shown.
- `149/toolsmith_si.py`: `Cyc` engine (cycles allowed, truncation N with stability check `loewy_N`), `fosse(A, i)` -> J, S_i, Hom; `certify(A, k, child)` -> End(T) table, assoc, iso both ways, `certified` (acyclic only, OwnCat). `si` (1 s; `--direct` sympy 341 s), `cyclic NR` (50 draws 406 s; 120 overran), `cert` (1 s).
- S_i = 0 at all 16 E-357/E-368 rows (forced: acyclic). Cyclic sample: 76 on-cycle vertices, gate and isTilting refuse all 76 (22 with S > 0); J = 0 & S > 0 only in the hand control (aba,bab), also refused. Library cannot take a step with S_i != 0 (E-359 + E-369 argument). 0 cyclic children in 107 gate-admitted steps on E-357 walk nodes (cf. E-204).
- Own mistake: pre-registered truth for 2-cycle I=(aba) as S=1,J=0; correct is J=1,S=1 (x = bab). Disclosed.

## Beliefs
- On acyclic parents with legal relations, `isTiltingAtVertex` = Hom J = 0 (E-351); and S_i = 0 trivially; on library steps J + S_i = 0 <=> J = 0.
- Every SNF-changing key-kept step seen so far (n = 11, 12, F and F/R) is J != 0 non-tilting silting; no J = 0 step has changed SNF.
- End^0(T) ~ child even on J != 0 steps (child = End of a silting complex); certificate must check J, not just iso.
- The 14-class 3 components are a lower bound; nothing Cartan-level separates them (E-317).
- Next bottleneck in walks: `isInIdeal` in the gate (~25 %).

## Would do next
- Independent `cohom()`/`torsion()` rebuild on b5/a4/a5 (E-371 blocking check) if the skeptic has not done it.
- Does the n = 12 exit end node join a 33-class LNA? F/R ball from the end node (plan first; keys in toolsmith_exit_paths.jsonl).
- Scoped memo for `procedure.isMutable` / `_minimalGenerators` (isInIdeal), with equal-output regress.
- OVERNIGHT (not approved): 14-class d8 (~16 700 CPU-s, 20-min shards).
- H-023 leftovers: non-LNA acyclic parents n = 7-10 with commutativity relations (experimentalist can use `certify`).
