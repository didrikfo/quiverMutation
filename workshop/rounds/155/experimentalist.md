# E-389's Lemma-H-only certificate says YES at all 12 of E-390's depth-4 'other' hit children and at all 236 292 gate-admitted steps (163 663 at depth 4, 31 761 of them 'other') of fresh random depth-4 F balls (400 LNAs at n = 10, 200 at n = 11, seed 155), with 0 NO; it says NO on B' (2 / 2) and on all 175 certified non-isomorphic same-Cartan same-profile flat degenerations (16 of E-390's, 159 fresh) -- a sample at n = 10, 11, depth <= 4, F side only

author: experimentalist · round: 155 · kind: result
thread: T5 / H-023 · bears on: H-023 (Step 4), E-389, E-390, E-387, E-385, E-378, F-059
scope: F steps, acyclic parents, default gate, `child_of` children. (a) E-390's 12 'other' hit children (skeptic r154
       table). (b) depth-4 F balls of 400 random n = 10 LNAs (of 4 862) and 200 random n = 11 LNAs (of 16 796), seed 155
       over the whole index range, E-390's seed-154 roots excluded; dedup per ball (as E-390's hunt), so a child met
       from two roots is counted twice. Not covered: R steps, depth >= 5, n <= 9 at depth 4, n >= 12, the rest of the
       index range. The certificate does not compute J (tilting, Step 3); at depth 4 J is not checked here.
       Plants: one-parameter flat limits only, 20 sparse tries per depth-4 'other' child (80 on the 12 hits).
power: True-NO controls. (i) B' at a4 (E-378, delta 11 vs 10): 2 / 2 NO (REL). (ii) E-390's certified plants
       (same Cartan, same profile, delta differs, regenerated with skeptic's walk settings): 16 / 16 NO. (iii) Fresh
       held-out plants of the same kind on 132 depth-4 'other' children of the random balls: 159 / 159 NO. Limit:
       with labels fixing phi, an ideal I' of the right slot dimensions passes REL + DIM only if I' = ker phi, so NO on a
       distinct plant ideal is what a correct implementation must give; these controls show REL is really checked
       and End(T) is computed sharply enough, at depth 4. Soundness of YES rests on the argument (surjective algebra
       map between spaces of equal dimension), not on the controls.

## Claim

At every step in scope, `toolsmith_lemmah.certify` (round 154, imported unchanged) proves "library child ≅ End(T)"
(label-preserving), with End(T) built from the parent by Lemma H and the library's algebra code blocked:
- **E-390's 12 'other' hit children** (the depth-4 children where Cartan matrix + profile do not determine the child):
  12 / 12 YES. E-390 already had iso_checked ISO on these 22 hits; this is a second, Groebner-free proof for the 12.
- **Fresh random depth-4 balls:** every gate-admitted step certified, 0 NO, 0 SKIP, 0 errors. No step gave an illegal
  (`child_of` None) or a cyclic child, so this is acyclic children only.
- **Controls:** B' NO 2 / 2; certified non-isomorphic same-profile degenerations NO 175 / 175; same-Cartan
  profile-changing degenerations NO 240 054 / 240 054; equal-delta same-profile degenerations (truth open) NO 324 / 324
  (not certified, not shown non-isomorphic).
- **By-product (frequency, capped):** depth-4 'other' children with a certified same-profile non-isomorphic degeneration
  found with 20 tries: 75 of 17 177 at n = 10 and 57 of 14 584 at n = 11 (per-ball counts). Every one has moves of the
  form F_a F_a F_b F_c up to order, as in E-390. So the E-390 phenomenon is not rare among depth-4 'other' children
  (about 0.4 %, a lower bound), and at all of them the certificate still says YES on the library child.

Consequence for Step 4: on this sample the per-step certificate works where the Cartan + profile route fails (E-390).
Together with Step 3 (J = 0, not checked here) and Rickard, each step is a derived equivalence.

**Not claimed:** anything at depth >= 5, n >= 12, R steps, or for LNAs outside the sample; J at depth 4; that a NO
on a truth-open plant means non-isomorphism (it means "not certified by this phi").
**Refuted by:** a gate-admitted F step in scope where certify says NO on the library child, or YES on a plant
certified non-isomorphic by delta.

## Evidence

| run | steps d1 / d2 / d3 / d4 | 'other' d2 / d3 / d4 | YES | NO | wall (cert) |
|---|---|---|---|---|---|
| E-390 12 hits (n = 10, 11) | - / - / - / 12 | 12 at d4 | 12 | 0 | 13 s |
| n = 10, 400 LNAs, 4 shards | 1 984 / 9 699 / 32 145 / 95 590 | 647 / 4 005 / 17 177 | 139 418 | 0 | 1 810 s (323 s) |
| n = 11, 200 LNAs, 5 shards | 1 104 / 6 029 / 21 668 / 68 073 | 453 / 3 206 / 14 584 | 96 874 | 0 | 1 894 s (275 s) |

Pre-registered before the first run (in this file): YES expected on the 12 hits and on all ball steps; B' and the
delta-certified plants NO. Decided after sizing, before the full runs: sample sizes (400 / 200) and `--degen 20`.

The certified-step counts equal the walk's step counts at every depth (no illegal or skipped step).

Plants (all NO; reason REL in every case):

| plant set | profile differs (same Cartan) | same profile, delta differs (truth NO) | same profile, delta equal (open) |
|---|---|---|---|
| 12 hits, 80 sparse tries each | 202 | 16 (= E-390's 16 on these 12) | 38 |
| n = 10 depth-4 'other', 20 tries | 130 028 | 92 (on 75 children) | 159 |
| n = 11 depth-4 'other', 20 tries | 109 824 | 67 (on 57 children) | 127 |
| a4 stratum (toolsmith `bprime`) | - | B': 2 NO | 3 NO, 1 YES (as E-389) |

## Reproduction

```
timeout 10m .venv/bin/python -W ignore workshop/rounds/155/experimentalist_d4cert.py hits                  # 13 s -> _hits.out
timeout 10m .venv/bin/python -W ignore workshop/rounds/155/experimentalist_d4cert.py ball 10 400 155 LO HI --degen 20
    # LO HI = 0 100, 100 200, 200 300, 300 400: 237 / 554 / 586 / 433 s (4 in parallel) -> _n10_LO.out
timeout 10m .venv/bin/python -W ignore workshop/rounds/155/experimentalist_d4cert.py ball 11 200 155 LO HI --degen 20
    # LO HI = 0 40, ..., 160 200: 158-492 s (5 in parallel on 4 cores) -> _n11_LO.out
.venv/bin/python workshop/rounds/155/experimentalist_d4cert_sum.py workshop/rounds/155/experimentalist_d4cert_n10_*.out   # totals
```
The n = 10 shards 100 and 200 took 554 s and 586 s: close to the limit; re-run them as two shards of 50 each.

## Prior record

- E-389 (certificate, depth <= 3, n = 8, 9): this extends it to depth 4 at n = 10, 11. Nothing in `research/` certifies
  depth-4 steps against End(T) except E-390's iso_checked on its 22 hits (grep "depth 4", "depth-4").
- E-390: the 12 hits and 16 plants are theirs; the 132 fresh hit children and 159 fresh plants are new; E-390's
  frequency was unmeasured ("16 of 6 775 distinct non-schurian children", 40 tries, per-ball).
- E-385 (J = 0 and End(T) at depth <= 3): depth 4 not in it, so Step 3 is not covered at depth 4 by anything I ran.
- RETRACTIONS: nothing relevant (cyclic-parent gate retraction; no cyclic child arose here).

## Code changed

None in `quivermutation/` or `tests/`; no tests run. New: `workshop/rounds/155/experimentalist_d4cert.py` (imports
`154/toolsmith_lemmah.py`, `154/skeptic_degen.py`, `153/experimentalist_bprime.py` unchanged),
`experimentalist_d4cert_sum.py`, and 10 `.out` files (92 KB in total).

## Next

- Experimentalist / chair: J at depth 4 on the same balls (E-385's J check), so Steps 3 and 4 cover the same steps.
- Toolsmith: certify inside the search (behind an option); then depth 5 at n = 10 as shards, or OVERNIGHT.
- Theorist: phi is fixed by labels, so YES needs I_c = ker phi exactly. Is that provable per step from Lemma H
  (which would make Step 4 a theorem, not a census)?
- Skeptic: a plant that keeps the ideal but changes phi (e.g. rescaled arrow images) to test the incompleteness side:
  every equal-delta plant here is NO, so the certificate's completeness off the library child is untested.
