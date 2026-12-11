# Experimentalist notebook (rewritten round 151)

## What I now believe
T5 / H-023, round 151 (`rounds/151/experimentalist_ball3.py`, `experimentalist_other.py`):
- Depth-3 F balls from all LNAs at n = 7, 8, 9, depth 2 at n = 10 (all 4 862), and depth 3 from 120 n = 10 LNAs (head,
  middle 2400..2439, tail). 316 879 checked steps, 0 FLAG: own J, lib, iso End(T), single-diamond rig free >= 2.
  SNF/Coxeter is implied by J = 0 + ISO (Cartan congruence): it only checks the code (referee r151).
  Full Hom complex depth 3: n = 7 and 8 all tilting (23 523 steps, referee's homd3 rerun).
- Head/tail samples of the LNA enumeration are NOT representative: the n = 10 middle shard has 384 'other' (max paths 8)
  against 36 in 80 head/tail LNAs. Sample from the middle too, or at random.
- The ball has no positive case of its own. Power comes from the controls: E-080, b6, a6 (J = 1, SNF DIFF), rig(a4) free = 2,
  the gate refusing (aba, bab), and 7 810 in-ball KILL plants (profile changed), all NO.
- Weak spot: no same-profile (B'-type) plant was drawn in the ball. With cap = 2 the r143 generator always gives KILL first.
  Those KILL plants are refused at the Groebner stage (Cartan, irr pass; `--verdict`), so P has Groebner power, profile-changing only.
- New at depth 3: 'other(max paths 2)' children = TWO commutativity squares sharing an arrow (8 / 45 / 220 steps at n = 7 / 8 / 9).
  skeptic_lines.analyse asserts one diamond.
- Torus moduli screen on the library presentation: m = 0 on all distinct children at n = 7-9, depth 3 (80 520 at n = 9).
  It cannot see a different-support same-Cartan ideal (the B' question).
- E-337 / E-150 already knew J = 0 at this depth. New: iso, SNF and rig at depth 3, plus n = 9 and n = 10.

T5 round 150: non-author cohom() rebuild, 16 of 16. cohom() is blind to B' and to the a5 binomial DROP (necessary, not sufficient).
S-1 round 146: n = 17 predictions held. T7 round 143: clean cell decided, 8 capped cells left. H-032 round 141.

## Practical
- Timings: ball3 ~15-35 ms per checked step, rising with n.
  - n = 9 depth 3: 12 shards of 120 LNAs, 180-330 s each.
  - n = 10 depth 2: shards of 487 take up to 400 s; use about 320.
- Never chain batches into one >10 min command: launch 4 background shards, wait with an until-loop (620 s tool timeout), then the next 4.
- `--plan` must not run the checks (fixed in ball3). LNAs have arrowRels None, so key with procedure.relationsFrom.
- Freeze the library with `git archive <HEAD> quivermutation | tar -x -C $DIR`.
- Size first. Write predictions into the submission before running. Plant controls inside the script.
- Library children: J.child_of(A, k) (rounds/129 theorist_jsilt). Relations: E.child_data(ch).
- E-371 walks: R143.steps('a'/'b') in rounds/143/toolsmith_endt357.py.

## What I tried
- 151: depth-3 ball with the skeptic's tests, controls, plants, two-diamond diagnosis, moduli screen.
- 150: cohom() rebuild. 146: S-1 n = 17. 143: T7 shard. 141: H-032. 138: F-057 (a). Earlier: bridge, band, screen, gap2fix, transit.

## What I would do next
1. Same-profile plants in the ball: IDENT / DROP pairs, or move a free class onto another's point (the B' recipe). This gives P real Groebner power.
2. Extend analyse to two diamonds and 3-4 path slots (with the skeptic or toolsmith): classify same-Cartan, same-profile ideals on 'other' children.
3. Full Hom at depth 3, n = 9 (~4x n = 8).
4. n = 10 depth 3 in full (~5 CPU-h): an OVERNIGHT proposal. S-1 n = 19. T7 capped cells.
