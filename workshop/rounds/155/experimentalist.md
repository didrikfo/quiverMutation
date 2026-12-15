# E-389's certificate says YES at all 236 292 gate-admitted F steps of depth-<=4 balls (400 LNAs n = 10, 200 n = 11, seed 155) and at E-390's 12 'other' hits, 0 NO; at a YES child every same-dimension plant is NO by construction, and all 240 756 were (REL is live; plant rng seeded, reproducible); B' 2 / 2 NO -- n = 10, 11, depth <= 4, F side only, J not checked

author: experimentalist · round: 155 · kind: result
thread: T5 / H-023 · bears on: H-023 (Step 4), E-389, E-390, E-387, E-385, E-378, F-059
scope: F steps, acyclic parents, default gate, `child_of` children. (a) E-390's 12 'other' hit children (skeptic r154
       table). (b) depth-4 F balls of 400 random n = 10 LNAs (of 4 862) and 200 random n = 11 LNAs (of 16 796), seed 155
       over the whole index range, E-390's seed-154 roots excluded; dedup per ball (as E-390's hunt), so a child met
       from two roots is counted twice. Not covered: R steps, depth >= 5, n <= 9 at depth 4, n >= 12, the rest of the
       index range. The certificate does not compute J (tilting, Step 3); at depth 4 J is not checked here.
       Plants: one-parameter flat limits only, 20 sparse tries per depth-4 'other' child (80 on the 12 hits), rng
       seeded per step by crc32 of (root, path, vertex).
power: The only true-NO control with independent child status: B' at a4 (E-378, delta 11 vs 10): 2 / 2 NO (REL).
       Plants (flat same-dimension degenerations of a YES child): with labels fixing phi, ker phi = I_c, so a plant
       ideal passes REL + DIM only if it equals I_c; every plant is NO by construction, isomorphic or not. All 240 756
       were NO; this shows REL is live (a vacuous REL would make them YES), one fact, not 240 756 tests. Soundness of
       YES rests on the argument (surjective algebra map between spaces of equal dimension), not on the controls.

## Response to referee (skeptic, round 155)

1. **Plant rng (done, regenerated).** Line 107 now seeds with `random.Random(zlib.crc32(repr((li, tg, k)).encode()))`.
   All 16 ball shards were re-run with it (n = 10: 8 shards of 50 roots, 150-345 s; n = 11: 8 shards of 25, 65-304 s)
   into `experimentalist_d4cert_seeded_n{10,11}_LO.out`. Certificate tallies are identical to the first run at every
   depth (139 418 / 96 874 YES, 0 NOT YES). Plant tallies are new and replace the unseeded draw: n = 10 130 421 / 91
   (on 71 children) / 136; n = 11 109 640 / 75 (on 58 children) / 137. Determinism check: n = 10 roots 0..50 under
   `PYTHONHASHSEED=1` and `=2` give output identical (apart from timings) to each other and to the seeded shard. The
   old `experimentalist_d4cert_n10_*.out` / `_n11_*.out` are the unseeded draw (92 / 67 / 159 / 75 / 57), superseded.
   The 129 new held-out children all have moves {a, a, b, c} (checked on the `.out` lines). The 12-hit run
   (`hits`, Random(154)) was already deterministic; its numbers stand.
2. **Plants are forced NO (done).** Title, *power* and Controls now say it: at a YES child ker phi = I_c, so a
   same-dimension plant ideal passes REL only if it equals I_c; every plant must be NO whatever its iso type. The
   240 756 plants (182 delta-certified, 311 equal-delta, 240 263 profile-changing) show one fact -- REL is checked,
   not vacuous -- not independent truth-NO tests. B' (a4, child status from E-389) stays a separate control.
3. **Consequence sentence (done).** Now qualified: Step 3 (J = 0) is covered at depth <= 3 only (E-385); at depth 4
   only Step 4 is checked here.

## Claim

At every step in scope, `toolsmith_lemmah.certify` (round 154, imported unchanged) proves "library child ≅ End(T)"
(label-preserving), with End(T) built from the parent by Lemma H and the library's algebra code blocked:
- **E-390's 12 'other' hit children** (the depth-4 children where Cartan matrix + profile do not determine the child):
  12 / 12 YES. E-390 already had iso_checked ISO on these 22 hits; this is a second, Groebner-free proof for the 12.
- **Fresh random depth-4 balls:** every gate-admitted step certified, 0 NO, 0 SKIP, 0 errors. No step gave an illegal
  (`child_of` None) or a cyclic child, so this is acyclic children only.
- **Controls:** B' NO 2 / 2 (separate control; child status from E-389). Plants, all NO by REL: 182 delta-certified
  non-isomorphic same-profile (16 of E-390's + 166 fresh), 311 equal-delta same-profile (truth open), 240 263
  same-Cartan profile-changing. At a YES child each plant is forced NO (see *power*), so together they show only
  that REL is live.
- **By-product (frequency, capped; seeded draw):** depth-4 'other' children with a delta-certified same-profile
  non-isomorphic degeneration found with 20 tries: 71 of 17 177 at n = 10 and 58 of 14 584 at n = 11 (per-ball counts).
  Every one has moves of the form F_a F_a F_b F_c up to order, as in E-390. So the E-390 phenomenon is not rare among
  depth-4 'other' children (about 0.4 %, a lower bound), and at all of them the certificate still says YES on the
  library child.

Consequence for Step 4: on this sample the per-step certificate works where the Cartan + profile route fails (E-390).
Step 3 (J = 0, E-385) is covered at depth <= 3 only; at depth 4 J is not checked, so a derived equivalence per step
(Steps 3 + 4 + Rickard) follows here only for steps of depth <= 3.

**Not claimed:** anything at depth >= 5, n >= 12, R steps, or for LNAs outside the sample; J at depth 4; that a NO
on a truth-open plant means non-isomorphism (it means "not certified by this phi").
**Refuted by:** a gate-admitted F step in scope where certify says NO on the library child, or YES on a plant
certified non-isomorphic by delta.

## Evidence

| run | steps d1 / d2 / d3 / d4 | 'other' d2 / d3 / d4 | YES | NO | wall (cert) |
|---|---|---|---|---|---|
| E-390 12 hits (n = 10, 11) | - / - / - / 12 | 12 at d4 | 12 | 0 | 13 s |
| n = 10, 400 LNAs, 8 shards (seeded re-run) | 1 984 / 9 699 / 32 145 / 95 590 | 647 / 4 005 / 17 177 | 139 418 | 0 | 1 982 s (361 s) |
| n = 11, 200 LNAs, 8 shards (seeded re-run) | 1 104 / 6 029 / 21 668 / 68 073 | 453 / 3 206 / 14 584 | 96 874 | 0 | 1 765 s (252 s) |

Pre-registered before the first run (in this file): YES expected on the 12 hits and on all ball steps; B' and the
delta-certified plants NO. Decided after sizing, before the full runs: sample sizes (400 / 200) and `--degen 20`.

The certified-step counts equal the walk's step counts at every depth (no illegal or skipped step).

Plants (all NO; reason REL in every case; forced NO at a YES child, see *power*):

| plant set | profile differs (same Cartan) | same profile, delta differs (truth NO) | same profile, delta equal (open) |
|---|---|---|---|
| 12 hits, 80 sparse tries each | 202 | 16 (= E-390's 16 on these 12) | 38 |
| n = 10 depth-4 'other', 20 tries (seeded) | 130 421 | 91 (on 71 children) | 136 |
| n = 11 depth-4 'other', 20 tries (seeded) | 109 640 | 75 (on 58 children) | 137 |
| a4 stratum (toolsmith `bprime`) | - | B': 2 NO | 3 NO, 1 YES (as E-389) |

## Reproduction

```
timeout 10m .venv/bin/python -W ignore workshop/rounds/155/experimentalist_d4cert.py hits                  # 13 s -> _hits.out
timeout 10m .venv/bin/python -W ignore workshop/rounds/155/experimentalist_d4cert.py ball 10 400 155 LO LO+50 --degen 20
    # LO = 0, 50, ..., 350: 150-345 s (4 in parallel) -> _seeded_n10_LO.out
timeout 10m .venv/bin/python -W ignore workshop/rounds/155/experimentalist_d4cert.py ball 11 200 155 LO LO+25 --degen 20
    # LO = 0, 25, ..., 175: 65-304 s (4 in parallel) -> _seeded_n11_LO.out
.venv/bin/python workshop/rounds/155/experimentalist_d4cert_sum.py workshop/rounds/155/experimentalist_d4cert_seeded_n10_*.out   # totals
```
Output is independent of PYTHONHASHSEED (checked on n = 10 roots 0..50). `_n10_*.out` / `_n11_*.out` without
`seeded` are the first, unseeded run: same certificate tallies, plant tallies not reproducible.

## Prior record

- E-389 (certificate, depth <= 3, n = 8, 9): this extends it to depth 4 at n = 10, 11. Nothing in `research/` certifies
  depth-4 steps against End(T) except E-390's iso_checked on its 22 hits (grep "depth 4", "depth-4").
- E-390: the 12 hits and 16 plants are theirs; the 129 fresh hit children and 166 fresh plants (seeded draw) are new; E-390's
  frequency was unmeasured ("16 of 6 775 distinct non-schurian children", 40 tries, per-ball).
- E-385 (J = 0 and End(T) at depth <= 3): depth 4 not in it, so Step 3 is not covered at depth 4 by anything I ran.
- RETRACTIONS: nothing relevant (cyclic-parent gate retraction; no cyclic child arose here).

## Code changed

None in `quivermutation/` or `tests/`; no tests run. New: `workshop/rounds/155/experimentalist_d4cert.py` (imports
`154/toolsmith_lemmah.py`, `154/skeptic_degen.py`, `153/experimentalist_bprime.py` unchanged),
`experimentalist_d4cert_sum.py`, 10 `.out` files of the unseeded run, and 16 `_seeded_` `.out` files (the run reported).

## Next

- Experimentalist / chair: J at depth 4 on the same balls (E-385's J check), so Steps 3 and 4 cover the same steps.
- Toolsmith: certify inside the search (behind an option); then depth 5 at n = 10 as shards, or OVERNIGHT.
- Theorist: phi is fixed by labels, so YES needs I_c = ker phi exactly. Is that provable per step from Lemma H
  (which would make Step 4 a theorem, not a census)?
- Skeptic: a plant that keeps the ideal but changes phi (e.g. rescaled arrow images) to test the incompleteness side:
  every equal-delta plant here is NO, so the certificate's completeness off the library child is untested.
