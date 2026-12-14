# A held-out positive control for E-387 exists among 'other' children, found only at depth 4: in depth-4 F balls of 40 random LNAs (n = 10, 11) and a4's root, 12 'other' library children (12 non-isomorphic algebras, 6 binomial-core configurations, 4 up to chain length) have certified same-Cartan, same-profile, non-isomorphic flat degenerations and E-387's frozen criterion says B-PRIME on all 12; 9 more children are free >= 2 diamonds (a4's mechanism, not held-out power); iso_checked refuses all 40 plants (NO:groebner); none found at depth <= 3 in E-387's 2 295 children or the balls (one-parameter limits, capped tries); idealBasis / _nullSpace agree with own code on every call (capped random-LNA sample, F side)

author: skeptic · round: 154 · kind: result
thread: T5 / H-023 · bears on: H-023 (Step 4), E-387, E-385, E-378, E-377, F-059
scope: F steps, default gate, acyclic children. Plants: flat degenerations in_w(g I) of the child's ideal (w an integer
       weight on the arrows, g = id or one unipotent substitution a -> a + lam q), 40-80 random (w, g) per child: a
       family of one-parameter limits, not the whole same-Cartan variety. Hunt: depth <= 4 F balls of 25 random n = 10
       LNAs and 15 random n = 11 LNAs (seed 154, whole index range), plus LNA 303500030 (a4's root). Re-screen: E-387's
       2 295 children (depth <= 3). Not covered: R steps, depth >= 5, two-parameter limits, n >= 12, most of the n = 10/11
       index range (40 of 21 658 LNAs). Tries: 40 sparse per hunt child, 60-80 in the re-screen. Held-out power: the
       12 'other' children only (6 binomial cores, 4 up to chain length); the 9 diamonds are a4's calibrated mechanism.
power: (i) E-387's criterion: B-PRIME on the 12 held-out 'other' children, 12 / 12 (truth NO certified by delta = dim
       Der_E, iso-free); iso_checked says NO:groebner on 40 / 40 certified plants. (ii) my screen: a4 (truth B', E-378)
       found untuned; a5, b5 (rigid, E-377) nothing. (iii) audit: planted dimension-preserving corruptions caught,
       idealBasis 16 / 16 where the span changed (4 no-op on full slots, not flagged), _nullSpace 4 / 4.

## Response to referee

Referee: theorist, minor revision. All four required items done. Title, Scope, Power, Claims 1-3 changed.
1. **Split the 21 (done).** Held-out power is now claimed on the 12 'other' children only. The 9 free >= 2 diamonds
   are "consistent with theory": a4's calibrated mechanism, explained by E-377's count. Every free >= 2 diamond the
   hunt met is a certified hit (10 / 10 incl. a4), and E-385 has none at depth <= 3: they first appear at depth 4.
   New: 303500030 F1F3F4F1 has a4's presentation up to relabelling (scalars ignored), as do 2154 F1F1F4F3 = F1F3F4F1
   and 1664 F2F2F5F4 = F2F4F5F2. So the 21 are 18 up to relabelling.
2. **Claim 3 narrowed (done):** the referee's wording, with the caps stated (40 / 60-80 tries, one-parameter, n = 11 on 16 balls).
3. **Minimum depth (done):** the referee's BFS re-run as `skeptic_mindepth.py` (24 s): all 22 at minimum depth 4.
4. **'Other' signatures (done by script; `skeptic_sig.py`, `.out`, 14 s).**
   (0) Quiver + Cartan up to relabelling (an algebra invariant): 12 classes, so the 12 are pairwise non-isomorphic
   (a proof); 3984 / 6656 / 12694 are not one child three times.
   (b) The library's binomial generators and their arrows, up to relabelling, give 6 classes:
   {303500030 F4F4F8F9}, {505 F3F3F5F6}, {505 F3F5F6F3},
   C3 = {303500030 F4F4F9F8, 3173 F1F1F5F6, 3984 F3F3F6F7, 12694 F4F4F7F8},
   C4 = {3173 F1F1F6F5, 3984 F3F3F7F6, 6656 F2F2F6F7, 12694 F4F4F8F7}, C5 = {6656 F2F2F7F6}.
   Ck = one commutative square plus one binomial with term lengths 2 vs k, a single pattern with a chain lengthened.
   So there are 4 configurations up to chain length. Note that (b) is presentation-level, not ideal-level.

## Claim

1. **The positive control.** There are gate-admitted F steps, other than a4, whose library child B = kQ/I has a
   same-Cartan, same-profile ideal I' that is NOT isomorphic to B (delta(I') = delta(I) + 1 or + 2) and differs from I
   only in the subspace of some slots (1 to 10 slots, same dimension in every slot). I' is the flat limit t -> 0 of
   t^w . g I, so it is a degeneration, as a4's B' is. Found: 21 such children, all at depth 4 (n = 10: LNAs 505, 1664,
   2154, 3173, 3984; n = 11: 6656, 12694, and five more in the ball of 303500030). 12 of the 21 are 'other' children
   (max paths in a slot 3 or 4): 12 non-isomorphic algebras, 6 binomial cores, 4 up to chain length (Response, 4).
   9 are free >= 2 diamonds, a4's mechanism (E-377, E-378). They are consistent with theory, not new evidence.
2. **E-387's criterion has held-out power on the 'other' children.** `experimentalist_bprime.classify_step`, imported
   unchanged (frozen family, frozen truth, frozen NO rule), says B-PRIME on the 12 'other' children (6 core
   configurations, all depth 4, moves F_a F_a F_b F_c up to order). It also says B-PRIME on the 9 diamonds and a4,
   which test only the calibration. Its iso leg (iso_checked vs End(T), Own engine) refuses every certified plant of
   mine (40 / 40, at the Groebner stage after Cartan and irr pass), 0 MISS; the child is ISO to End(T) on 22 / 22. So E-387's caveat "power undemonstrated away from a4" is
   answered for 'other' children, on 6 configurations (4 up to chain length). That is narrower than "21 / 21".
3. **No same-profile degeneration found at depth <= 3 in this sample; every hit found is at minimum depth 4 in its
   ball** (BFS, `skeptic_mindepth.out`). E-387's 2 295 children: 0 same-profile among 20 107 degenerations (60-80
   tries, sparse; 19 916 dense; no move shared with E-387). Hunt balls: 40 sparse tries per child, one-parameter
   limits; at n = 11 the depth <= 3 part rests on 16 balls. So E-387's reading "Cartan + profile pin the 'other'
   children down" holds on its depth <= 3 sample and fails at depth 4. A sampled statement, not a structural one.
4. **Audit (agenda 1d).** On exactly this case (equal slot dimensions, different slot subspaces) the library's
   `arrowPaths.idealBasis` spans equal own spans in 1 278 / 1 278 slot checks (child and plant), sees all 69 slots where
   child and plant differ, `isInIdeal` agrees with own membership on 92 / 92 plant generators; inside the library's own
   computation of these children and of E-387's 188 n = 8 walks, 3 995 idealBasis calls and 910 `procedure._nullSpace`
   calls (58 with a >= 2-term kernel vector) match own code. By reading, `_rowReduce`, `reduceAgainstPivots` and
   `_nullSpace` are correct over Q; nothing to fix.
- Bearing on Step 4: none of this is a counterexample (every child is ISO to End(T)). It says that at depth 4 a check by
  Cartan matrix and profile alone CANNOT certify the child: the Groebner leg of iso_checked is load-bearing there, as at
  a4. Any proof of Step 4 that goes through "the child is determined by its dimensions and profile" fails at depth 4.
- Not claimed: that depth <= 3 children are rigid (a sample and a family of limits); the frequency of hits at depth 4
  (capped sample: 16 of 6 775 distinct non-schurian children in the 40 random balls); anything about R steps or depth >= 5.
- Refuted by: a certified plant on which iso_checked says ISO, or a held-out child on which classify_step says NONE
  FOUND; a same-profile degeneration of a depth <= 3 child in E-387's sample.

## Evidence

Held-out children (`skeptic_degen_heldout.out`; my plants = certified degenerations; family = E-387 classify_step):

| step (root, moves) | kind | max paths | my plants: certified NO / iso NO:groebner | E-387 stratum: cert. NO / ISO | verdict |
|---|---|---|---|---|---|
| 303500030 F1F1F4F3 (= a4, calibration) | diamond free=2 | 2 | 1 / 1 | 2 / 3 | B-PRIME |
| 303500030 F1F1F3F4 | diamond free=3 | 2 | 5 / 5 | 13 / 2 | B-PRIME |
| 303500030 F1F3F4F1, F4F8F9F4 | diamond free=2 | 2 | 1 / 1 each | 2 / 3, 1 / 3 | B-PRIME |
| 303500030 F4F4F8F9, F4F4F9F8 | other | 4 | 3 / 3, 1 / 1 | 37 / 11, 12 / 13 | B-PRIME |
| n10:505 F3F3F5F6, F3F5F6F3 | other | 3 | 3 / 3, 1 / 1 | 18 / 8, 4 / 13 | B-PRIME |
| n10:1664 F2F2F4F5 | diamond free=3 | 2 | 6 / 6 | 7 / 2 | B-PRIME |
| n10:1664 F2F2F5F4, F2F4F5F2 | diamond free=2 | 2 | 1 / 1 each | 1 / 3 each | B-PRIME |
| n10:2154 F1F1F3F4 | diamond free=3 | 2 | 6 / 6 | 13 / 2 | B-PRIME |
| n10:2154 F1F1F4F3, F1F3F4F1 | diamond free=2 | 2 | 1 / 1 each | 2 / 3 each | B-PRIME |
| n10:3173 F1F1F5F6, F1F1F6F5 | other | 4 | 1 / 1 each | 46 / 51, 26 / 59 | B-PRIME |
| n10:3984 F3F3F6F7, F3F3F7F6 | other | 4 | 1 / 1 each | 14 / 35, 8 / 41 | B-PRIME |
| n11:6656 F2F2F6F7, F2F2F7F6 | other | 4 | 1 / 1 each | 14 / 35, 8 / 41 | B-PRIME |
| n11:12694 F4F4F7F8, F4F4F8F7 | other | 4 | 1 / 1 each | 14 / 35, 8 / 41 | B-PRIME |
| total, 22 steps (21 held out) | 12 other | | 40 / 40 | | 22 / 22 |

Identical counts do not mean identical children: 3984 / 6656 / 12694 are distinct, with cores C3/C4, C4/C5, C3/C4.
All 22 children: `child ISO` (iso_checked, a proof).

Depth <= 3 re-screen of E-387's sample (`skeptic_degen_n*.out`): n = 8 188 children, 1 650 degenerations (sparse) /
1 546 (dense); n = 9 1 194, 10 459 / 10 406; n = 10 913, 7 998 / 7 964: every one changes the profile; 0 same-profile.
Typical 'other' child: two diamonds, each with one binomial; every degeneration of a binomial is a monomial (profile).
Hunt (`skeptic_hunt_n10.out`, `_n11.out`, `_a.out`): n = 10 25 LNAs, 10 713 steps, 3 473 non-schurian children, 12 hits;
n = 11 15 LNAs, 9 101 steps, 3 302 non-schurian children, 4 hits; 303500030 alone: 500 steps, 6 hits. All hits depth 4.
Audit (`skeptic_audit.out`): idealBasis corrupted on 20 calls, span changed 16, flagged 16 (4 no-op, 0); _nullSpace 4 / 4.

## Reproduction

```
timeout 10m .venv/bin/python -W ignore workshop/rounds/154/skeptic_degen.py controls --family                 # 4 s
timeout 10m .venv/bin/python -W ignore workshop/rounds/154/skeptic_degen.py sample 8 0 1000 --tries 80 --sparse  # 18 s
timeout 10m .venv/bin/python -W ignore workshop/rounds/154/skeptic_degen.py sample 9 LO HI --tries 60 --sparse    # LO HI = 0 600, 600 1200: 130 s each
timeout 10m .venv/bin/python -W ignore workshop/rounds/154/skeptic_degen.py sample 10 LO HI --tries 60 --sparse   # 0 460, 460 1000: 285 s each
timeout 10m .venv/bin/python -W ignore workshop/rounds/154/skeptic_hunt.py 10 25 4 154                           # 228 s
timeout 10m .venv/bin/python -W ignore workshop/rounds/154/skeptic_hunt.py 11 15 4 154                           # 284 s
timeout 10m .venv/bin/python -W ignore workshop/rounds/154/skeptic_hunt.py 11 0 4 0 --lna 303500030              # 35 s
timeout 10m .venv/bin/python -W ignore workshop/rounds/154/skeptic_degen.py walk 10:505 F3F3F5F6 --tries 80 --sparse  # 1-3 s per step; one per HIT line
timeout 10m .venv/bin/python -W ignore workshop/rounds/154/skeptic_audit.py sample8                              # 10 s
timeout 10m .venv/bin/python -W ignore workshop/rounds/154/skeptic_mindepth.py                                   # 24 s
timeout 10m .venv/bin/python -W ignore workshop/rounds/154/skeptic_sig.py                                        # 14 s
```
Dense runs (no `--sparse`): `skeptic_degen_n{8,9,10}.out` (n = 10: 554 s). `walk` takes a class name or `N:INDEX`.

## Prior record

E-387 (power away from a4 undemonstrated): answered for 'other' children (Claim 2). E-378/E-377: a4 the only known B'.
E-385 (no free >= 2 diamond at depth <= 3, n <= 10): consistent. E-371: different steps. New: depth-4 'other'
B'-type children; flat degenerations as plants; the idealBasis/_nullSpace audit. grep `degenerat`, `in_w`, `depth 4`
in research/: nothing. RETRACTIONS: nothing relevant.

## Code changed

None in library or tests. New: `skeptic_degen.py` (imports E-387's script unchanged), `skeptic_hunt.py`,
`skeptic_audit.py` (patches only inside its run); after review `skeptic_mindepth.py`, `skeptic_sig.py`.

## Next

- theorist: Step 4 cannot go through "dimensions + profile determine the child" at depth 4; any proof must use the ideal
  itself (Lemma H / Fosse's rule), or the per-step Groebner certificate (maverick/toolsmith route) must be the argument.
- experimentalist: rerun E-387's classifier on depth-4 'other' children (random, sharded); frequency unmeasured here.
- toolsmith: test the Lemma-H-only certificate on these 21 steps (18 up to relabelling); dims-only would pass my plants.
