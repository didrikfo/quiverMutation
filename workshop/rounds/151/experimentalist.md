# Depth-3 F balls out of every LNA at n = 7, 8, 9 (depth 2 at n = 10; depth 3 on 120 of 4 862 n = 10 LNAs, head, middle and tail): 0 of 316 879 checked gate-admitted F steps has J != 0, a library disagreement, a non-iso End(T) (hence no SNF/Coxeter change) or a single-diamond child with >= 2 free classes; 19 210 'other' steps are unclassified (m = 0 screen at n <= 9 only); full Hom complex tilting on all 23 523 depth-3 steps at n = 7, 8

## Response to referee (theorist r151, minor revision)
1. Done. SNF/Coxeter is not an independent leg: on a step with J = 0 the complex T is tilting, so Cartan(End(T)) is a unimodular
   congruence of the parent's (Happel); `iso_checked` (stage 'cartan') already equates the child's Cartan with End(T)'s. So
   "inv same" is implied by J = 0 + ISO and only tests the code; it fires only where J != 0 (C1, C2). Title and Claim say so.
   ">= 2 free classes" is now restricted to single-diamond children in title and Claim; 'other' steps per row are in table 2.
2. Done, and re-run. The n = 10 depth-3 row is in table 2. The 80-LNA sample was head and tail of the enumeration. I re-ran the
   referee's middle shard (LNAs 2400..2439, `experimentalist_ball3_n10d3_2400.out`, 219 s): 5 076 steps, all J = 0, lib True,
   inv same, ISO, 0 FLAG, 140 KILL plants NO, and 384 'other' (6 / 112 / 258 / 7 / 1 at max paths 2 / 3 / 4 / 6 / 8), against
   0 and 36 'other' at the head and tail. Identical to the referee's counts. The head/tail sample was not representative; the
   n = 10 depth-3 row now covers 120 LNAs (13 130 steps) and the totals include the middle shard.
3. Done. "No relation with more than 4 terms" is scoped to n <= 9 (the moduli screen ran there only); n = 10 has an 8-path slot.
4. Done (`--verdict` flag added; `experimentalist_ball3_n7_verdict.out`, 154 s, every other counter identical to the committed
   n = 7 run; also on the middle n = 10 shard). The stage that said NO is **Groebner** on all 121 + 140 plants: the KILL
   plants have the child's Cartan and irr counts, so the cheap stages pass and the Groebner basis is [1]. So the plants do give
   Groebner-stage power, but only on profile-changing ideals. Same-profile (B'-type) power is still C3 + E-378. The stage was
   not recorded on the n = 8, 9, 10-d2 shards (old flag-less runs); the 7 810 there are NO, stage not shown.
5. Done, one case further. The referee's script, copied as `experimentalist_homd3.py`, re-run: n = 7 4 137 / 4 137 depth-3 steps
   tilting (as the referee had), and n = 8 (4 shards, 101-136 s) 19 386 / 19 386 tilting, 0 skipped; E-080 control False each run.

author: experimentalist · round: 151 · kind: negative
thread: T5 / H-023 · bears on: H-023, E-377, E-371, E-378, skeptic r149 (D)
scope: F steps only, out of every LNA of length n, gate `mutationIsPossibleAtVertex`, acyclic legal children only.
       n = 7, 8, 9: depth <= 3, all LNAs. n = 10: depth <= 2, all 4 862 LNAs; depth 3 only from LNAs 0..39, 2400..2439, 4822..4861.
       Literal dedup inside each shard (a labelled algebra is expanded once), so counts are distinct (parent, k) steps per shard.
       Not covered: R steps; depth >= 4; the full Hom complex (L2 direct) at depth 3 beyond n = 8; cyclic parents
       (none occur: a cyclic child is not expanded); free classes of the 19 210 'other' steps (rig() cannot count them;
       a torus screen on the library presentation at n <= 9 only, Evidence part 3). In-ball plants are KILL only (see Power).
power: pre-registered controls, every one as predicted (`experimentalist_ball3_controls.out`):
       C1 E-080 @4: J = 1, lib False, SNF and Coxeter DIFF -> FLAG. C2 E-357 b6 F7, a6 F8: J = 1, lib False, SNF DIFF -> FLAG.
       C3 rig(a4 child) = 'diamond affine free=2 NONRIGID?' (truth: two isoclasses, E-378); rig(a5) = free=1 (truth: one).
       C4 J = 0 / S_0 = 1 plant (aba, bab): gate False (True only with allowCycleAbove).
       In-ball: on every 25th checked J = 0 step, the first 2 round-143 plants of the child (same quiver, same Cartan);
       all 7 950 were KILL plants with a changed factorisation profile (truth NO), and iso_checked said NO on 7 950;
       on the 261 where the stage was printed (n = 7, n = 10 middle) it was NO:groebner (Cartan and irr passed).
       Moduli screen: says m = 1 on a planted Gr(2, 4) slot (truth 1), m = 0 on a square and a Kronecker pair (truth 0).

## Claim
On every gate-admitted F step with an acyclic legal child, at depth <= 3 from every LNA of length 7, 8 and 9, at
depth <= 2 from every LNA of length 10, and at depth 3 from 120 LNAs of length 10, none of the following happens:
- own J != 0, or own J disagrees with the library;
- iso_checked(End(T) on the Own engine, child) is not ISO;
- rig() finds a single-diamond child with >= 2 free classes (the 'other' steps, 19 210 in all, are not classified).
SNF(C + C^T) and the Coxeter polynomial never change, but that is implied by J = 0 + ISO (Cartan congruence), not a separate test.
At depth 3, n = 7 and 8 (23 523 steps), the full Hom complex (`H.TH.test`) also says tilting on every step.
S_i != 0 cannot occur: every expanded parent is acyclic, so S_i = 0 by E-369. The gate refuses the C4 plant.
On the steps rig() cannot classify (the 'other' children), the library presentation has torus coefficient-moduli
count m = 0 at n = 7-9 depth <= 3 (80 520 distinct children at n = 9). This rules out a coefficient modulus of that
presentation only. It does not rule out a different ideal with the same Cartan and profile, as B' is at a4.
- Not claimed: anything at depth >= 4. E-151 / E-147 put the first J != 0 steps at depth 5 and beyond, so this ball sits
  inside the region already expected to be all-J = 0.
- The ball has no positive case of its own. Every NO comes from a control or a plant.
- Refuted by: any FLAG at a wider depth or n; a profile-changing plant that iso_checked calls ISO; a child in the ball
  with two non-isomorphic same-Cartan, same-profile ideals.

## Evidence
1. The ball (`experimentalist_ball3.py`, per-link tests imported unchanged from `rounds/149/skeptic_ball2.py`). The depth 1 and 2
counts at n = 7, 8 equal the skeptic's r149 counts (462 / 1 596; 1 716 / 6 798).

| n | depth | LNAs | steps checked (d1 / d2 / d3) | J = 0, lib True, inv same, ISO | FLAG | plants profNO -> NO | CPU |
|---|---|---|---|---|---|---|---|
| 7 | 3 | 132 / 132 | 462 / 1 596 / 4 137 | 6 195 | 0 | 121 / 121 | 74 s |
| 8 | 3 | 429 / 429 | 1 716 / 6 798 / 19 386 | 27 900 | 0 | 685 / 685 | 534 s (4 shards) |
| 9 | 3 | 1 430 / 1 430 | 6 435 / 28 743 / 89 331 | 124 509 | 0 | 3 281 / 3 281 | 53 min (12 shards) |
| 10 | 2 | 4 862 / 4 862 | 24 310 / 120 835 / - | 145 145 | 0 | 3 631 / 3 631 | 65 min (12 shards) |
| 10 | 3 | 120 (0..39, 2400..2439, 4822..4861) | d3 only: 13 130 | 13 130 | 0 | 232 / 232 | 420 s |

Total: 6 195 + 27 900 + 124 509 + 145 145 + 13 130 = 316 879 checked steps, 0 FLAG.

1b. Full Hom complex, depth 3 (`experimentalist_homd3.py`, referee's): n = 7 4 137 / 4 137 and n = 8 19 386 / 19 386 tilting.

2. rig() classes of the J = 0 children (steps, not distinct children):

| n, depth | schurian H2 = 0 | diamond torus free=1 | diamond affine free=1 | free >= 2 (single diamond) | other: all (max paths 2 / 3 / 4 / 5 / 6 / 8) |
|---|---|---|---|---|---|
| 7, <= 3 | 4 034 | 1 418 | 571 | 0 | 172 (8 / 151 / 13 / 0 / 0 / 0) |
| 8, <= 3 | 16 046 | 6 753 | 3 676 | 0 | 1 425 (45 / 1 057 / 309 / 14 / 0 / 0) |
| 9, <= 3 | 64 181 | 30 044 | 20 824 | 0 | 9 460 (220 / 6 063 / 2 973 / 146 / 58 / 0) |
| 10, <= 2 | 79 376 | 29 407 | 28 629 | 0 | 7 733 (0 / 3 943 / 3 790 / 0 / 0 / 0) |
| 10, d3, 120 LNAs | 9 165 | 2 617 | 928 | 0 | 420 (12 / 138 / 262 / 0 / 7 / 1) |
| of which 2400..2439 | 2 673 | 1 532 | 487 | 0 | 384 (6 / 112 / 258 / 0 / 7 / 1) |

- 'other(max paths 2)' is new at depth 3. All of them are children with TWO minimal diamonds, each a commutativity
  square with Cartan 1 on it, sharing an arrow. Example LNA114 (04000) F2 F1 F3: 1-2-6 = 1-3-6 and 4-3-6 = -4-5-6.
  `analyse` asserts a single diamond, so rig() cannot count them. By hand: the two binomials use the private arrows 1->2
  and 4->5, so their characters are independent and the torus normalises both coefficients (the m = 0 below).

3. Moduli screen (`experimentalist_other.py`, distinct children of the walk). m = (number of term ratios) - rank of their
arrow-exponent vectors:

| n, depth <= 3 | distinct children | m = 0 (ratios 0 / 1 / 2 / 3) | m > 0 | two-diamond children |
|---|---|---|---|---|
| 7 | 4 459 | 2 862 / 1 467 / 130 / 0 | 0 | 8 |
| 8 | 18 966 | 10 849 / 7 145 / 959 / 13 | 0 | 45 |
| 9 | 80 520 | 41 667 / 32 885 / 5 808 / 160 | 0 | 220 |

- No child at n <= 9 has a relation with more than 4 terms (n = 10 depth 3 has a slot with 8 paths).
- m = 0 means only this: rescaling arrows reaches every nonzero coefficient choice on the library's supports.
- The B'-type question remains open on the 'other' children: is there another same-Cartan, same-profile ideal with a
  different support? Answering it needs the skeptic's slot classification extended past 2 paths per slot.

## Reproduction
```
timeout 10m .venv/bin/python -W ignore workshop/rounds/151/experimentalist_ball3.py controls          # 4 s
timeout 10m .venv/bin/python -W ignore workshop/rounds/151/experimentalist_ball3.py 7                 # 74 s
timeout 10m .venv/bin/python -W ignore workshop/rounds/151/experimentalist_ball3.py 8 LO HI           # LO HI = 0 110, 110 220, 220 330, 330 429; 100-152 s each
timeout 10m .venv/bin/python -W ignore workshop/rounds/151/experimentalist_ball3.py 9 LO HI           # 12 shards of 120 (last 1314 1430); 183-329 s each
timeout 10m .venv/bin/python -W ignore workshop/rounds/151/experimentalist_ball3.py 10 LO HI --depth 2   # shards as the .out names; 248-400 s
timeout 10m .venv/bin/python -W ignore workshop/rounds/151/experimentalist_ball3.py 10 0 40 --check-from 3   # 53 s (4822 4862: 148 s; 2400 2440 --verdict: 219 s)
timeout 10m .venv/bin/python -W ignore workshop/rounds/151/experimentalist_ball3.py 7 --verdict       # plant stage, 154 s
timeout 10m .venv/bin/python -W ignore workshop/rounds/151/experimentalist_homd3.py 7 0 132           # 83 s; n = 8: LO HI = 0 110 ... 330 429, 101-136 s
timeout 10m .venv/bin/python -W ignore workshop/rounds/151/experimentalist_other.py 0                # moduli-screen controls, 1 s
timeout 10m .venv/bin/python -W ignore workshop/rounds/151/experimentalist_other.py 9 3              # 6 min 24 s (n 7: 11 s, n 8: 66 s)
```
Outputs: `experimentalist_ball3_controls.out`, `experimentalist_ball3_n{7,8_*,9_*,10d2_*,10d3_*}.out`, `experimentalist_other_*.out`, `experimentalist_ball3_n7_verdict.out`, `experimentalist_ball3_n10d3_2400.out`, `experimentalist_homd3_n{7,8_*}.out`.

## Prior record
- skeptic r149 (D): the same tests at depth <= 2, n = 5-8 (counts reproduced here). Depth 3, n = 9, 10 are new.
- E-337: library `isTiltingAtVertex` had 0 False on 162 902 depth-3 ball steps at n = 10. That covers the L1 J part, from F-041 roots.
- E-150: depth-4 forward edges from LNAs are all J = 0 (n = 6, 7; n = 8 partial).
- So "J = 0 throughout" is known in kind. New here: End(T) iso and rig() at depth 3, full Hom at depth 3 (n = 7, 8), the in-ball plants, and the two-diamond children.
- E-378 / skeptic r149: a4 has a degenerate orbit B'. The C3 control is that case.

## Code changed
None in the library. New scripts: `workshop/rounds/151/experimentalist_ball3.py` (`--verdict` added after review), `experimentalist_other.py`, `experimentalist_homd3.py` (referee's). No tests touched.

## Pre-registration (written into this file before any run; kept verbatim in substance)
- Plants C1-C4 and P as in Power, with the predictions stated there. All held.
- Ball prediction: 0 J != 0, 0 library disagreement, 0 inv DIFF, 0 non-ISO, 0 free >= 2; 'other' grows with depth. All held.
- The moduli screen and the two-diamond diagnosis were NOT pre-registered. They were added after seeing 'other(max paths 2)' in
  the n = 7 output. My first truth for the Kronecker control ("1 modulus") was wrong: x/y and u/v rescale both coefficients.
- Weak point of P: cap = 2 gave only KILL plants (profile changed; NO at the Groebner stage, review item 4). No same-profile
  (B'-type) plant was drawn, so the ball's power on a same-profile NO is C3 plus r149, not P.

## Next
- skeptic / toolsmith: extend `skeptic_lines.analyse` to two diamonds and to 3-4 path slots, giving the same-Cartan,
  same-profile classification on the 'other' children. That is the open B'-type question in this ball.
- experimentalist: full Hom complex at depth 3, n = 9 (~4x n = 8). Same-profile plants in the ball (IDENT / DROP pairs first,
  not KILL). n = 10 depth 3 in full: the middle shard is ~1.5x the head/tail rate, so ~5 CPU-hours; an OVERNIGHT.md proposal.
