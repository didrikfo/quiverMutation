# A per-step certificate "library child ≅ End(T)", with End(T) built from the parent by Lemma H alone and the arrow map fixed by labels (no `reduce`, mutation, Groebner or iso search inside it), says YES at all 152 409 gate-admitted steps of E-385's n = 8, 9 depth-3 balls (10 885 'other' children among them) and at 60 library children (`child_of`) with a cycle through i*, from random parents; a further 1 050 cyclic children that `child_of` refuses are certified as `procedure.reduce(mutateAtVertex)`, not as search steps. It says NO on a4's B' (2/2). The balls contain no cyclic child

## Response to referee

Referee: skeptic, minor revision. All counts below were recounted from the committed `toolsmith_lemmah_random_s{151,7,1,2,3}.out` files.
1. **Title and Results narrowed (done).** Per seed, cyclic-through-k* children refused by `child_of` / legal: 151: 204 / 10; 7: 206 + 1 SKIP / 10; 1: 228 / 14; 2: 194 + 1 SKIP / 15; 3: 218 / 11. Total 1 050 YES + 2 SKIP refused, 60 YES legal. This matches the referee's split (1 052 / 60). The recount also found 7 refused *acyclic* children (7: 4; 1, 2, 3: 1 each) inside the 4 618 acyclic YES, so the library steps from random parents are 4 611 acyclic + 60 cyclic = 4 671. Title, *Scope* (c), Results and Prior record now say this.
2. **Step 4 paragraph (done).** On the acyclic ball it now says this re-confirms E-385 by an independent route; for cyclic children only the 60 legal steps bear on Step 4.
3. **Engine plants in *power* (done).** Cited the referee's four engine plants (hdrop, dzero, dlong, mulzero: every plant that changed the computation gave NO, 0 YES), with the note that the k*-column homotopy code is never exercised on a cyclic-through-k* child. The *Next* item asking for this audit is removed. I did not re-run the referee's scratch script (it is not committed), so these numbers are the referee's, not mine.


author: toolsmith · round: 154 · kind: tool
thread: T5 / H-023 · bears on: H-023 (Step 4), E-385, E-387, E-386, E-384, E-383, E-382, E-378, F-059
scope: F side, acyclic parents, default flags. (a) All of E-385's n = 8 and n = 9 depth-3 F balls, with the same walk, the same dedup and the same shards. The step counts match E-385 exactly: 27 900 and 124 509 steps, with 1 425 and 9 460 'other' children. Not covered: n = 7 or n = 10, R steps, depth >= 4. (b) The 16 E-357 rows at n = 11 (14 with J = 0, 2 with J = 1), plus 3 hand cases. (c) Children with a cycle through i*. They come only from random parents (round-151 generator, 4-6 vertices, seeds 151, 7, 1, 2, 3, 400 draws each, 5 730 steps); there are none in the balls. Only 60 of them are library children (`child_of` takes the step); 1 050 (+ 2 skipped by a path cap, > 4 000 paths) are steps `child_of` refuses, certified as `procedure.reduce(mutateAtVertex)` and not bearing on Step 4. The certificate does not compute J: tilting (Step 3) is E-385's J check, not this one.
power: **True-NO control:** a4's B' (E-378: same quiver, Cartan matrix and factorisation profile as the a4 child, but not isomorphic, since delta = 11 vs 10). Result: 2 of 2 NO (REL). This code was written without looking at B', so for this test B' is held out (it was the calibration case of E-387, not of this certificate). **Map-level:** a sign flipped on one term of a relation, with the Cartan matrix unchanged. Result: NO on 9 / 9 at E-357, 1 425 / 1 425 'other' children at n = 8, 822 / 822 'other' children in the n = 9 shard 600-720, and 466 / 466 cyclic children. These plants show that φ is no longer a homomorphism; whether the planted algebra is still isomorphic to End(T) is open, because a sign flip can be a rescaling (E-387). **Engine plants (referee, round-154 review, not re-run by me):** errors planted in `EndT` itself (a null-homotopy pivot dropped, a d_C component zeroed or replaced by a longer path, products through k* zeroed) on the n = 8 ball (LNAs 0-79) and seed 151: every plant that changed the computation gave NO (0 YES). Gap: the k*-column homotopy code is never exercised on a cyclic-through-k* child (those 50 children have no null-homotopic maps), so it is tested on acyclic children only. **Dimension-detectable:** DROP (one relation removed): never YES (2 247 + 16 NO; on cyclic children 522 NO, and 588 SKIP because the planted algebra is not proved finite-dimensional). SWAP (the child of a neighbouring step): 16 / 16 NO.

## Claim

`certify(Q, rels, k, Qc, Rc)` in `workshop/rounds/154/toolsmith_lemmah.py` decides whether a candidate child B = kQ_c/I_c is isomorphic to End(T), where T = ⊕_{x≠k} P_x ⊕ (⊕_α P_{t(α)} → P_k) is the Okuyama-Rickard complex of the acyclic parent. It uses only the parent and B's own presentation.
- **End(T).** Built with E-382's convention, Hom(T_y, T_x) in slot (x, y). Each slot is chain maps modulo null-homotopic maps of two-term complexes, by exact linear algebra on the parent (the own `Cyc` engine, round 149). The code asserts that homotopies vanish outside the k*-column (G3). So the k*-row is Lemma H's kernel and the k*-column its cokernel, and End(P_k*) is a solved linear system; it is not assumed to be k.
- **The arrow map φ** is fixed by the `_Arrows` tag of each arrow:
  - a carried arrow a ↦ a;
  - a composite (β, α) ↦ βα;
  - a flip α* ↦ the projection C → P_{t(α)};
  - rbar_r ↦ (r/α)_α, checked to be a chain map.
- **YES** needs three checks:
  - REL: φ kills every relation of B;
  - SURJ: the arrow images generate End(T), with exact slot ranks;
  - DIM: dim e_xBe_y = dim Hom(T_y, T_x) in every slot. For a cyclic Q_c, B's dimension is made exact first: every path of length N is shown to lie in I_c by explicit membership in span{u·ρ·v}, with no truncation.

  Then φ is a surjective algebra map between spaces of equal dimension, so it is a label-preserving isomorphism. The guard `nolib` blocks the library's `reduce`, `mutateAtVertex`, `quiverMutationAtVertex`, `reducePathAlgebra`, `relationsFrom` and the ideal code while the certificate runs, and a guard control is printed. The library child is built outside the guard and is only read.
- **Results.** YES on every step in scope (tables below), with 0 NO. The NO counts are the planted controls in *power*.

At these steps, Step 4 is therefore replaced by a per-step proof of "library child ≅ End(T)", as maverick proposed in round 152. On the acyclic balls this re-confirms E-385 by an independent route (no new fact). For cyclic children only the 60 legal steps bear on Step 4; the 1 050 refused ones do not. Together with E-385's J = 0 (Step 3) and Rickard, this gives a derived equivalence at each step. Whether that route avoids E-381's F1-F3 is left to the theorist.

**Not claimed:**
- Anything for steps not run (n = 10, the depth-3 n = 10 sample, n >= 11 balls).
- That the library is correct in general.
- Anything about J. The certificate also says YES at the J = 1 rows b6 and a6, as expected: End(T) is defined for silting T too.
- A NO means only "not certified by this φ". It does not show non-isomorphism.

**Refuted by:** a step where `certify` says YES but B is not isomorphic to End(T) (a soundness bug), or a gate-admitted step in scope that prints NO.

## Evidence

| run | steps | YES | NO | SKIP | 'other' children (YES) | cert time / total |
|---|---|---|---|---|---|---|
| hand (Fosse Ex. 3.1; r150 a(g+g'); r150 cyclic) | 3 | 3 | 0 | 0 | - | 0 s |
| E-357 (n = 11) | 16 | 16 | 0 | 0 | - | 0 s / 1 s |
| E-385 ball n = 8, LNAs 0-429, depth 3 | 27 900 (1 716 / 6 798 / 19 386) | 27 900 | 0 | 0 | 1 425 | 51 s / 136 s |
| E-385 ball n = 9, 12 shards, depth 3 | 124 509 (6 435 / 28 743 / 89 331) | 124 509 | 0 | 0 | 9 460 | 622 s / 1 747 s |
| random parents, 5 seeds × 400 | 5 730 | 5 728 | 0 | 2 | - | ~6 s / ~60 s each |

- The ball counts (steps, depths, 'other') equal E-385's `151/experimentalist_ball3_n{8,9}_*.out` exactly.
- **Ball:** 0 cyclic children and 0 children that `child_of` refuses. This agrees with the skeptic's E-386 walks, which found no cyclic child up to n = 8 depth 4.
- **Random parents:**
  - 4 618 acyclic children, all YES (4 611 library children; 7 that `child_of` refuses).
  - Children with a cycle through k*: **60 library children, all YES** (10 / 10 / 14 / 15 / 11 for seeds 151 / 7 / 1 / 2 / 3). A further 1 050 that `child_of` refuses (a relation through a repeated vertex; 204 / 206 / 228 / 194 / 218) are YES as `procedure.reduce(mutateAtVertex)`, and 2 of those are SKIP. These 1 050 are true statements about that algebra, not about a step the search takes.
    - dim End(P_k*) over all 1 110 (the `.out` histogram does not split legal / refused) ranges from 1 to 10: 10 with 1, 540 with 2, 398 with 3, 84 with 4, 59 with 5, 4 with 6, 13 with 7, 1 with 8 and 1 with 10 (summed over the five seeds).
    - N (the proved nilpotency length) is 3 to 7.
  - 0 cyclic children not through k*. 0 errors.
  - The hand cyclic case reproduces the r150 referee's hand count: total dimension 14, End(P_1*) of dimension 2.
- **a4 stratum:** 6 same-Cartan, same-profile candidates. B' is NO on 2 / 2. The 3 equal-delta candidates are NO (uncertified, truth open). 1 is YES, so that candidate is proved isomorphic to End(T) and hence to the child; this agrees with E-387, where every same-stratum candidate outside B' was isomorphic.
- **Cost:** about 4 ms per step for the certificate. That is about 10x less than E-385's OwnEndT + iso_checked per step, and the walk (library gate and child) now dominates.

## Reproduction

```
timeout 10m .venv/bin/python -W ignore workshop/rounds/154/toolsmith_lemmah.py hand        # <1 s  -> toolsmith_lemmah_hand.out
timeout 10m .venv/bin/python -W ignore workshop/rounds/154/toolsmith_lemmah.py controls    # 1 s   -> toolsmith_lemmah_controls.out (E-357, plants, SWAP, B')
timeout 10m .venv/bin/python -W ignore workshop/rounds/154/toolsmith_lemmah.py ball 8 0 429 --other [--plants]   # 136 s -> _n8.out, _n8_plants.out
timeout 10m .venv/bin/python -W ignore workshop/rounds/154/toolsmith_lemmah.py ball 9 LO HI --other              # 150-330 s per shard; shards
   0 120 240 360 480 600 720 840 960 1078 1196 1314 1430 (E-385's) -> _n9_LO.out; shard 600 720 also with --plants (67 s)
timeout 10m .venv/bin/python -W ignore workshop/rounds/154/toolsmith_lemmah.py random 400 --seed=S   # S = 151, 7, 1, 2, 3; 56-75 s each
```

## Prior record

- **E-385** already compared the library child with End(T) at every one of these acyclic steps. It used OwnEndT (an own engine, built from the parent) and `iso_checked`, which runs a sympy Groebner search for some label-preserving isomorphism with a 60 s cap. On the acyclic ball this submission is therefore a **re-confirmation by an independent route**, not a new fact. What differs:
  - the arrow images are fixed by the labels, with no search and no Groebner, so no UNDECIDED outcome is possible;
  - the Hom spaces come from Lemma H's closed form;
  - the code that builds and compares is guarded against calling the library;
  - it runs about 10x faster.
- **E-384** certified that `reduce` is an isomorphism (pre-Note vs post-Note child) on 1 038 cyclic-through-i* children. **E-386** proved finite-dimensionality for them. Neither compared a cyclic child with End(T). The cyclic-through-k* comparisons with End(T), with End(P_k*) ≠ k (60 library children, plus 1 050 refused ones as `reduce(mutateAtVertex)`), are new as far as I can find: I grepped `research/` for "End(P", "cycle through i*", "Lemma H" and "certificate".
- B' is from **E-378** / **E-387**.

## Code changed

- None in `quivermutation/` or `tests/`, so no tests were run.
- New: `workshop/rounds/154/toolsmith_lemmah.py` and its `.out` files (84 KB in total).
- Imported unchanged: `149/toolsmith_si.py` (Cyc), `151/toolsmith_lemmas.py` (build), `153/experimentalist_bprime.py` (B' candidates, delta, is_other), `143/toolsmith_endt357.py` (E-357 steps).

## Next

- **Experimentalist / chair:** run `ball 10` (n = 10 depth 2 from all LNAs, and E-385's 120-LNA depth-3 sample) to cover E-385's full range, including its remaining 'other' children. This takes about 12 shards; plan with `--plan`.
- **Theorist:** does "child ≅ End_K(T) per step, plus J = 0, plus Rickard's Morita theorem" remove the need for E-381's D^b form (F1-F3) at the certified steps? If so, F-059 could be extended per step without Step 4.
- **Skeptic / experimentalist:** a cyclic-through-k* parent family where the k*-column homotopy code is non-trivial, so the engine plant `hdrop` can fire there; and more legal cyclic children than 60.
- **Toolsmith:** make `certify` a callable inside the search, behind an option, so that every walk step carries its certificate.
