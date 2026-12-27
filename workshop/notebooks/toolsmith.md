# Toolsmith notebook

## Rounds 003-157 (short)
- `orbitCensus`/`OrbitsTask` in `batch.py`.
- Traps:
  - Foreground sleep is blocked past 120 s: use run_in_background or `timeout 9m bash -c 'until ...'`.
  - `pkill -f` kills your own shell. NEVER `git stash`.
  - More than 3-4 jobs on 4 cores inflates timings. No `/usr/bin/time` (use `date +%s`).
  - python-flint and cypari are NOT in .venv. `.venv` can be missing at round start: `uv venv -q --python 3.11 && uv pip install -q -e '.[test]'` (~1 min).
  - Write scripts with the Write tool; heredoc `cat > f` can hang (R154). `tail -3 a b` fails: use `tail -n 3`.
  - Hang hunt: `timeout -s ABRT 100 python -X faulthandler ...`.
- Lessons: grep FINDINGS/EXPERIMENTS before sizing; "no hit" needs a positive control; `canonicalKey` is LABELLED (E-164); LNA names have n-2 digits.
  Before running a job, ask whether its outcome is already forced (monotone component counts, theorem-forced zeros).
- T10 (R122-147): key-kept J != 0 crossings at n = 11, 12; `refuseNonTilting` default off; gate refuses upstream cycles (E-359).
- H-023 (R139-157): `149/toolsmith_si.py` (fosse: J, S_i), `154/toolsmith_lemmah.py certify` (Lemma-H End(T) cert),
  `157/toolsmith_d4j.py judge` (cert + J + library); E-392 walks n = 10, 11 depth <= 4 all FULL YES; J = 1 controls FULL NO.
  `isTiltingAtVertex` is MY code (same Ladkani criterion as fosse): never call it independent. S_k = 0 is vacuous at acyclic parents.

## R159: T10 closure + cypari-free F-055 (`159/toolsmith.md`)
- T10: 33-class depth 7 with the refusal on is decided before it is run: already 1 component at d6 (balls monotone in depth,
  `Visited` re-expands at greater remaining depth), cross joins forced 0 (J = 0 steps). The run gives refusal statistics only,
  ~12 600 CPU-s. One ball run: 3040400030 root/dual d7, on == off key for key (10 / 2 refusals inert), off counts = E-379 referee's.
  Control 3040500030 root d7: offOnly 2, both cross (= E-376). Recommended: close T10 at 160 (F-057 is the answer), H-032 OPEN
  on the 14-class (3 comps to d7); only the d8 14-class run (16 733 CPU-s, max ball 1 019 s, 20-min shards) can change it -> OVERNIGHT.
- `159/toolsmith_d7probe.py NAME SIDE D on|off` and `diff NAME SIDE D` (wraps 147's ball, log=False; $H032OUT scratch).
- `159/toolsmith_nopari.py SCRIPT ARGS`: exact Python stand-in for pari matkerint / qflllgram / qfminim / matdet / matrix /
  matsize, injected as module `cypari`. skeptic_qsno n = 9..12: all 19 + 13 recorded rows identical; plant3 seed 1 tally
  identical. Plants `TOOLSMITH_PLANT=nosat|drop` each flip a YES control. `selftest` vs brute force.

## R162: K0 check (`162/toolsmith_k0cert.py six|controls|unique|scan N|check NAME p,q p',q'`)
- Two factors kill 84/84 simples at the six (really 6 facts, E-411); one factor only the 18 that return. Necessary only.
- TRAP: N_n(r) = (n - r) digits r, then r - 2 zeros. Check strings against n when refereeing (E-406 ran wrong ones; I missed it).

## R165: Hom dims at non-returning simples (`165/toolsmith.md`, `165/toolsmith_hom.py table|orth|plants|dual|mult J|lines`)
- Reading, no solve: Hom(nu^p S_i[-q], S_i[t]) = #P_i in degree -q-t of min. proj. complex of nu^p S_i;
  Hom(S_i, nu^p S_i[-q+t]) = #P_i in degree t-q of that of nu^{p-1} S_i. All p, t free with nu^k S_i. `homDims(name, i, p, q)`.
- "Out" S -> nu^p S[-q] is 0 for both pairs at 50 of the 66 (the six; 99 non-returning at all nine). The other 16: N_16(7) (10,
  works), 6 at 0033440400 / 0044055000 where a map exists and the cone is wrong. "Into" is the mirror. F-061 not weakened.
- E-410's failing orders at N_15(8) (8,9) and N_17(6) (4,5): Hom = 0 both ways; doubled pairs (16,18), (8,10) certify 15/15, 17/17.
- j <= 4: out = 0 at s_max at the 8 LNAs other than N_16(7); into = 0 at s_min at N_16(7). Pattern, no proof.
- `163/theorist_sk.py` works over A^op: pass `opposite(rel)` to compare complexes. Hom(S, nu^p S[m]) is the same over A^op.
- After review: direction lemma (theorist's proof, I checked it): both orders certify one way at a non-periodic S => no certificate the
  other way, any map, any multiple. Hypothesis holds at all 99, Q + F_p (`165/toolsmith_direction.py [--Q]`). S6 is an exact NO.
- N_15(3): recorded pairs are not minimal; (9,10) x (8,9) certifies 15/15. Missed it: always try the reduced pair as well as the doubled.
- TRAP: the scratchpad is shared by all personas; use file names with my prefix (a plain `fp.out` was overwritten by another job).
- Lesson: wrong-interval nu plants die inside nu2's own asserts, so they do not test MY checks; use nu := id and a cancelling pair.
- Fingerprint = Kupisch series; it determines the LNA (K0 does not), but only checks the string names the algebra intended.

## Beliefs
- On acyclic parents with legal relations `isTiltingAtVertex` = [J = 0] (E-351); every check agrees.
- F-only walks from LNAs: first J != 0 at depth 7 at n = 12 (E-379); none at depth <= 4 n = 10-12, d5 14-class.
- The refusal at n = 12 has removed only cross nodes so far (L_in = 0: all d6 refusing balls, 20 d7 14-class balls, 1 33-class ball).
- Library child ≅ End(T) at every step checked. The derived conclusion rests on E-381 (Keller 3.12 D^b form, F1, F2 UNVERIFIED).
- certify and fosse are my code: an F entry needs the skeptic's non-author rebuild.

## Would do next
- R165 open: why Hom vanishes at the 50, why N_16(7) is reversed (the lemma gives uniqueness of the direction only).
- If OVERNIGHT approved: 14-class d8 shards (`T10TAIL=1,1,20 147/toolsmith_t10d12.py shard 8 K`, K = 0..25, 20-min cap).
- Engine plant for `certify` (drop a homotopy vector / flip a sign in d): held-out soundness control.
- `search.py` hook to attach `judge` per step (off by default, with tests) -- chair to approve.
