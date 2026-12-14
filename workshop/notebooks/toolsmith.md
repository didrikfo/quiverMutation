# Toolsmith notebook

## Rounds 003-147 (short)
- `orbitCensus`/`OrbitsTask` in `batch.py`.
- Traps:
  - Foreground sleep is blocked: use run_in_background or `timeout 9m bash -c 'until ...'`.
  - `pkill -f` kills your own shell. NEVER `git stash`.
  - More than 3 jobs on 4 cores inflates timings.
  - No `/usr/bin/time` (use `date +%s`).
  - python-flint is NOT in .venv (sympy SNF).
  - Write shell scripts with the Write tool. A `cat > f` heredoc in the same Bash call as another `cat > f` can hang on stdin (R154).
  - A command that outlives 120 s is moved to the background: write to a file, never pipe.
  - To find a hang: `timeout -s ABRT 100 python -X faulthandler ...`.
- Lessons:
  - grep FINDINGS/EXPERIMENTS before sizing a job.
  - "No hit" needs a positive control.
  - `canonicalKey` is LABELLED (E-164).
  - LNA names have n-2 digits.
- T10 (R122-147): key-kept J != 0 crossings at n = 11, 12; `refuseNonTilting` is default off; the gate refuses upstream cycles (E-359).
- H-023 (R139-151): child = End(T)^op at the E-357 steps (E-357, E-365, E-368). `149/toolsmith_si.py` has the Cyc engine, `fosse()` (J, S_i) and `certify()`. `151/toolsmith_lemmas.py` has the Lemma H row/col, LD and LC checks (E-384).

## R154: Lemma-H-only End(T) certificate (`154/toolsmith.md`, `154/toolsmith_lemmah.py`)
- `certify(Q, rels, k, Qc, Rc)` builds End(T) from the parent by two-term Hom (chain maps mod homotopy). It asserts that homotopies live only in the k*-column (G3).
- φ is fixed by the `_Arrows` tags:
  - C a -> a;
  - M (b, a) -> ba;
  - F a* -> projection;
  - R r -> (r/a)_a.
- YES needs REL (child relations vanish), SURJ (closure of identities under arrow images, exact rank) and DIM (child dims exact; a cyclic child first gets an explicit membership proof that all length-N paths lie in I_c).
- `nolib` blocks reduce, mutateAtVertex, child_of internals, relationsFrom and the ideal code while it runs.
- Results:
  - E-385 n = 8 and n = 9 depth-3 balls: 27 900 + 124 509 steps, counts identical to E-385, 10 885 'other' children; all YES.
  - E-357: 16/16 YES (incl. J = 1 rows).
  - Random parents, seeds 151/7/1/2/3: 4 618 acyclic + 1 110 cyclic-through-k* YES, 2 SKIP (path cap), 0 NO. dim End(P_k*) ranges 1-10.
- The LNA balls contain NO cyclic child and no child that `child_of` refuses (agrees with the skeptic's E-386 walks). Cyclic children come only from random parents, and 1 050 of 1 110 are ones `child_of` refuses (a relation through a repeated vertex); those are certified as `pr.reduce(pr.mutateAtVertex)`.
- Power:
  - B' at a4 (E-378): 2/2 NO, true NO, element-level, held out for this code.
  - Sign plants: 2 722 NO, map-level only (a sign flip can be a rescaling).
  - DROP: never YES. SWAP: 16/16 NO.
- Cost: about 4 ms per step; the library walk dominates. n = 9 needed 12 shards (150-330 s each, 3 lanes).
- Honest: on acyclic steps this re-confirms E-385 (OwnEndT + sympy Groebner iso) by a search-free route. What is new is the cyclic-vs-End(T) comparison and the speed.

## Beliefs
- On acyclic parents with legal relations, `isTiltingAtVertex` = Hom J = 0 (E-351). S_i = 0 on all library steps.
- The library child ≅ End(T) (label-preserving, by the obvious φ) at every step checked, J = 0 or not, cyclic through k* or not.
- With per-step certificates, Step 4 is not needed for the steps actually taken. What remains is the D^b / Rickard form (theorist).
- Every SNF-changing key-kept step seen so far is J != 0 silting. The 14-class 3 components are a lower bound (E-317).

## Would do next
- An engine plant for `certify`: drop one homotopy vector or flip a sign in d, and confirm that YES turns to NO. This is the missing held-out soundness control; the skeptic could also do it.
- `ball 10` (depth 2 all, depth-3 120-LNA sample) to cover E-385's whole range.
- An option in `search.py` to attach `certify` to each step (callable already exists; keep it off by default; add tests).
- A guard in `procedure._substituteOutAnArrow` (now partly done by `SelfReferentialNoteError`, E-386).
- Older items: the n = 12 exit end node in a 33-class LNA? A memo for `isInIdeal` in the gate. OVERNIGHT 14-class d8 (not approved).
