# On 2 295 random 'other' children (n = 8, 9, 10, depth <= 3 F balls of 550 random LNAs), no same-Cartan, same-profile wrong ideal turns up in a one/two-relation-change family widened until it found B' at a4: 23 440 same-stratum plants (18 696 pure coefficient rescalings, 4 744 structural), all proved isomorphic to the child; a4 is the calibration case, not a held-out control, so the family's same-profile power away from a4 is undemonstrated; a sample, not a rigidity proof

## Response to referee (theorist, round 153, minor revision)

1. **Power line (required 1): done, rewritten.** a4 is the case the family was widened on (PAIRS, DROP, REPAIR were added
   until a4 came out B-PRIME), so it is a calibration case, not a control. There is no held-out positive control: the
   same-profile power of the frozen family away from a4 is undemonstrated, and the *Power* line now says so plainly.
   The held-out positive the referee names (the skeptic's dimension-preserving Groebner-only plant, agenda 1d) does not
   exist yet -- it is the skeptic's open item -- and no other same-profile, same-Cartan non-isomorphic ideal is known on
   any quiver in the record (E-378's B' is the only one), so I could not run one this sitting.
2. **Split of 23 440 (required 2): done** in title, *Claim* and table, recounted from the eight `classify` outputs
   (`grep 'stratum plant'`, summed by kind): 18 696 pure `RECOEF` (9 316) or `PAIR:RECOEF+RECOEF` (9 380), i.e. torus
   rescalings; 4 744 structural (SWAP, IDENT, EXTEND, DROP in any combination, with or without REPAIR). Per n:
   n = 8 1 504 + 440, n = 9 9 668 + 2 483, n = 10 7 524 + 1 821. SWAP / EXTEND / IDENT need a path in the relation's slot
   outside its support (`rest` in `candidates`); where a slot holds only the relation's support they cannot occur. On the
   sample that is most relations (845 / 878, 6 478 / 6 655, 5 507 / 5 639 at n = 8 / 9 / 10; `experimentalist_bprime_resp.py
   syz`), so on most children the structural plants come from a few relations only.
3. **0 REPAIR rejections (required 3): done, one line plus a check.** REPAIR rejects a plant when a slot spans more than
   the child's ideal; at the controls this happens where the child's coefficients are special. New check (`experimentalist_bprime_resp.py
   syz N`, outputs `experimentalist_bprime_resp_syz{0,8,9,10}.out`): with generic random coefficients on every relation,
   each of the 3 controls has a slot that then spans MORE than the child's (a4, a5: slots (5, 9), (5, 10), rank 1 -> 2;
   b5: (5, 2), (5, 3)); none of the 2 295 sample children has one (0 / 188, 0 / 1 194, 0 / 913), although most have
   coefficient-blind overlap syzygies (167 / 1 141 / 907). So no change on the sample ever had a coincidence to break:
   consistent with 0 rejections there vs 518 at the controls. REPAIR (which made B' at a4) therefore only ever ADDED
   generators on the sample.
4. **Wider run (optional 4): done, cited and partly re-run.** The referee's wider family (coefficients {1, -1, 2, 3, -1/2},
   up to 400 random triples of single changes per child, REPAIR) on 462 children (188 n = 8, 253 n = 9 with max paths >= 4,
   21 n = 10 with max paths >= 5): NONE FOUND 462 / 462, 0 MISS, 0 REPAIR rejections (review of round 153). I copied the
   referee's script into `experimentalist_bprime_resp.py wide` and re-ran n = 8 (`experimentalist_bprime_resp_wide8.out`,
   141 s): 188 / 188 NONE FOUND, 6 372 stratum plants (1 118 of them triples) all proved ISO, 0 rejections. The triple
   sample is random, so counts differ slightly from the referee's (680 triples); the verdict is the same. n = 9 / 10 not
   re-run (each ~8 min, the referee's run stands).
- Scope and Bearing-on-Step-4 now carry "within this family" and the split; the a4 row of the control table is marked
  calibration.


author: experimentalist · round: 153 · kind: negative
thread: T5 / H-023 · bears on: H-023 (Step 4), E-385, E-378, E-377
scope: F steps, gate at default flags, acyclic children, depth <= 3 from LNAs drawn at random (seed 153) over the whole
       index range: n = 8 100 of 429, n = 9 300 of 1 430, n = 10 150 of 4 862 (every decile 7-37 LNAs). Every distinct
       'other' child of those balls is classified (188 / 1 194 / 913; no sub-sampling, no cap hit). n = 10 includes depth 3,
       outside E-385's n = 10 population (783 of 913). The unit is the LNA (cluster sample), not the step.
       Plants: one change on one relation or on two relations sharing an extension slot, then a completion (REPAIR);
       not every point of the same-Cartan, same-profile variety. Of the 23 440 same-stratum plants 18 696 are pure
       coefficient rescalings (RECOEF, RECOEF+RECOEF) and 4 744 are structural; SWAP / EXTEND / IDENT exist only where a
       relation's slot holds a path outside its support. The family was widened on a4 (calibration), not held out. Not covered: R steps, cyclic children, depth >= 4, n >= 11.
power: CALIBRATION, not a control: a4 (E-378, truth: exactly one other orbit B', a degeneration) is the case the family
       was widened on (PAIRS, DROP, REPAIR added until a4 came out B-PRIME). There the family finds B' (2 plants), delta =
       dim Der_E is 11 against the child's 10 (certified non-iso), iso_checked says NO:groebner on both. This shows the
       family can find a4's B'; it is no evidence it would find a B'-type ideal elsewhere. There is NO held-out positive
       control, so the same-profile power of the frozen family away from a4 is UNDEMONSTRATED. a5, b5 (truth: determined by
       Cartan + profile, E-377): NONE FOUND, as expected. In the sample: 83 279 profile-changing plants (truth NO, the
       profile is an invariant), iso_checked NO on 83 279. delta hand checks: square 3, zero square 4, Kronecker 4 (all held).
       Inside the sample the family made NO same-profile plant with truth NO, so NONE FOUND there may be a power failure
       of the family as much as rigidity. The profile-changing power is the old E-385 power.

## Pre-registration (written before any run of experimentalist_bprime.py, controls included; unchanged)
Unit: a distinct 'other' child (rig() of E-385 cannot read it) of a gate-admitted F step, drawn at random from the depth-3 F
balls of randomly drawn LNAs (seeded, whole index range, not head/tail) at n = 8, 9, 10.
Plants: one-relation changes of the library presentation (RECOEF, SWAP, EXTEND, KILL, IDENT; B' recipe generalised), kept
only if admissible and with the child's Cartan matrix AND factorisation profile ("same-stratum plants").
Truth (independent of the iso code): delta = dim Der_E (derivations killing the e_i), an isomorphism invariant computed
from the presentation by new code. delta(plant) != delta(child) => plant NOT isomorphic to the child (certified NO).
A degeneration such as B' has a larger automorphism group, so delta separates every degeneration.
Test: iso_checked(End(T) on the Own engine, plant), the test E-385's ISO verdicts rest on.
NO criterion (the test's power), fixed now:
- On every certified-NO plant iso_checked must say NO. One 'ISO' there is a MISS: the iso leg of E-385 then has a hole.
- iso_checked 'ISO' is a proof (round 145); on every ISO plant delta must equal delta(child), else a code bug (MISS).
- Child classification: B-PRIME if the stratum holds >= 1 certified-NO plant; OPEN if only NO verdicts with equal delta;
  NONE FOUND if every stratum plant is proved iso (or the stratum is empty). NONE FOUND is "rigid within this family", not rigid.
Controls with known truth (E-377 hand proofs, E-378): a4 child -> B-PRIME (B' must be found, certified, and refused);
a5, b5 children -> NONE FOUND. If a4 does not come out B-PRIME the plant family has no B' power and I say so.
delta hand checks: commutative square 3, zero-relation square 4, Kronecker 4.
Predictions: 0 MISS; the child itself ISO on every sampled step; some 'other' children are B-PRIME (two diamonds behave
like a4's two free classes); uncertified NO rare.

**What happened to the pre-registration (honest log).** The one-relation family as registered FAILED the a4 control
(NONE FOUND at a4: no B' power). B' needs two relations changed together (a4's second free class holds two generators) and
an extra generator in slot (1, 9). I added PAIRS (two relations with a common extension slot), DROP, and REPAIR (complete
a slot that came out too small with the child's ideal vectors, or with monomials first), re-ran the controls until a4 came
out B-PRIME, then froze the code and ran the sample once. The truth, the test and the NO criterion were not changed.
Prediction "some 'other' children are B-PRIME" was WRONG: none is.

## Claim
On every one of 2 295 distinct 'other' children of gate-admitted F steps (n = 8: 188, n = 9: 1 194, n = 10: 913; max
paths in a slot 2 to 8), drawn as all 'other' children of the depth <= 3 balls of 550 random LNAs:
- the child is ISO to End(T) (iso_checked; a proof), and its profile equals End(T)'s;
- every plant in the family with the child's Cartan matrix and profile (23 440: 18 696 pure coefficient rescalings,
  4 744 structural) is PROVED isomorphic to the child by iso_checked, and delta agrees on all of them (0 MISS of either
  kind); so no child is B-PRIME or OPEN within this family;
- all 83 279 profile-changing plants are refused.
Reading: inside this family (calibrated on a4, power elsewhere undemonstrated), Cartan + profile pin the 'other' children down, as at a5 and b5; the B' phenomenon of a4
(two free line classes in ONE diamond) did not recur. A guess, not checked: in the two-diamond children (86 with max
paths 2) each diamond carries its own binomial, so a coincidence move has nothing to coincide with.
- Not claimed: that the 'other' children are rigid in the full variety of same-Cartan ideals (the family is a finite set
  of moves; a stratum point needing three simultaneous changes, or coefficients outside {1, -1, 2}, is not tried).
  Not claimed: that iso_checked has same-profile power on these children; it was never handed a same-profile wrong ideal
  there, because the family produced none. Its same-profile power is a4's B' (2 of 2 refused) only.
- Bearing on Step 4, within this family only: the 'other' children no longer stand out. They behave like the single-diamond children E-385 read
  with rig(). The ISO verdicts there are proofs anyway; the open part of Step 4 stays a statement about `procedure.py`.
- Refuted by: a same-Cartan, same-profile ideal on one of these children with a different delta (or proved non-iso)
  -- i.e. a two-or-more-change move outside the family; or a MISS on any wider run.

## Evidence
Pre-registered control run (`experimentalist_bprime_controls.out`, 1.6 s):

| control | truth | stratum plants | certified NO (delta) | iso_checked on them | class |
|---|---|---|---|---|---|
| a4 F3 (calibration: family widened on it) | B' exists (E-378) | 5 | 2 (11 vs 10) | NO:groebner, 2/2 | B-PRIME |
| a5 F1 | rigid (E-377) | 2 | 0 | ISO 2/2 | NONE FOUND |
| b5 F7 | rigid (E-377) | 2 | 0 | ISO 2/2 | NONE FOUND |

Sample (`experimentalist_bprime_n{8,9_*,10_*}.out`):

| n | random LNAs | balls walked (steps d1/d2/d3) | 'other' children (d2 / d3) | max paths 2/3/4/5/6/8 | plants generated | same Cartan+profile: proved ISO (rescaling + structural) | certified NO | uncert. NO | profile-changing: NO | class |
|---|---|---|---|---|---|---|---|---|---|---|
| 8 | 100 / 429 | 423 / 1 732 / 4 970 | 188 (29 / 159) | 10/129/45/4/0/0 | 8 517 | 1 944 (1 504 + 440) | 0 | 0 | 6 573 / 6 573 | NONE FOUND 188 |
| 9 | 300 / 1 430 | 1 343 / 5 981 / 18 614 | 1 194 (180 / 1 014) | 51/807/308/25/3/0 | 55 133 | 12 151 (9 668 + 2 483) | 0 | 0 | 42 982 / 42 982 | NONE FOUND 1 194 |
| 10 | 150 / 4 862 | 770 / 3 876 / 13 066 | 913 (130 / 783) | 25/521/340/19/7/1 | 43 069 | 9 345 (7 524 + 1 821) | 0 | 0 | 33 724 / 33 724 | NONE FOUND 913 |
| all | 550 | | 2 295 | | 106 719 | 23 440 (18 696 + 4 744) | 0 | 0 | 83 279 / 83 279 | |

The child itself: iso_checked ISO and profile = End(T) profile on 2 295 / 2 295. No cap hit (cap 3 000 plants per child).
Max time per child: 1.1 s (n = 8), 6.2 s (n = 9), 8.7 s (n = 10).
Plant kinds in the stratum: RECOEF 9 316, PAIR:RECOEF+RECOEF 9 380 (torus rescalings, 18 696); structural 4 744 (largest:
PAIR:SWAP+RECOEF 856, PAIR:IDENT+RECOEF 510, PAIR:RECOEF+SWAP 428, SWAP 380, IDENT/DROP/EXTEND with REPAIR the rest);
every one proved ISO. No candidate overfilled a slot on the sample (0 rejected by REPAIR, against 518 at the controls):
every control has a slot where generic coefficients span more than the child's ideal, no sample child has one
(`experimentalist_bprime_resp_syz*.out`), so on the sample REPAIR only ever added generators.

## Reproduction
```
timeout 10m .venv/bin/python -W ignore workshop/rounds/153/experimentalist_bprime.py controls                 # 1.6 s
timeout 10m .venv/bin/python -W ignore workshop/rounds/153/experimentalist_bprime.py collect 8 100 3 153       # 14 s (9 300: 76 s; 10 150: 67 s)
timeout 10m .venv/bin/python -W ignore workshop/rounds/153/experimentalist_bprime.py classify 8 0 1000 --cap 3000 --profno   # 71 s
timeout 10m .venv/bin/python -W ignore workshop/rounds/153/experimentalist_bprime.py classify 9 LO LO+400 --cap 3000 --profno  # LO = 0, 400, 800; 539-572 s each, 7 shards in parallel on 4 cores
timeout 10m .venv/bin/python -W ignore workshop/rounds/153/experimentalist_bprime.py classify 10 LO LO+230 --cap 3000 --profno # LO = 0, 230, 460, 690; 531-578 s each
# response to referee
timeout 10m .venv/bin/python -W ignore workshop/rounds/153/experimentalist_bprime_resp.py syz N      # N = 0 (controls), 8, 9, 10: 0.3 / 7 / 107 / 296 s
timeout 10m .venv/bin/python -W ignore workshop/rounds/153/experimentalist_bprime_resp.py wide 8 0 1000 0   # 141 s
```
Sample files: `experimentalist_bprime_sample_n{8,9,10}.json` (LNA index + move list per child; collection outputs
`experimentalist_bprime_collect_n*.out`). On an idle machine the n = 9 / 10 shards take about half as long.

## Prior record
- E-385: the 19 210 'other' steps, unclassified; m = 0 torus screen at n <= 9 (presentation only, blind to B').
- E-378 / E-377: B' at a4, rigidity of a5, b5 (single diamond, skeptic's `analyse`). Used here as controls.
- E-380: cohom() does not separate B'. delta does (11 vs 10); HH dimensions were used before (E-entry at EXPERIMENTS.md
  l. 539, HH^0..2 over GF(32003)) for another purpose; delta = dim HH^1 + n - 1 on these quivers, exact over Q here.
- New: the 'other' children classified within a stated family on a random sample; same-profile plants with an
  independent truth (delta) and their outcome; the a4 B' found by a generic recipe, not by the hand-built slot analysis.

## Code changed
None in the library or tests. New script `workshop/rounds/153/experimentalist_bprime.py` (imports round 145/149/151
helpers unchanged; delta, REPAIR, plant family and sampler are new). Response script `experimentalist_bprime_resp.py`
(slot-syzygy check; the referee's wider family, copied).

## Next
- skeptic / theorist: a proof that a child whose 2-path diamonds carry at most one free line class each is determined by
  Cartan + profile would turn this sample into a statement; the 'other' classes here look like that.
- experimentalist: a held-out positive control for the frozen family (first candidate: the skeptic's agenda-1d plant once
  it exists; else a hand-built same-profile degeneration on a sample child with a coefficient-sensitive slot -- none of
  the 2 295 has one). Three-change and wider-coefficient plants: partly done by the referee (462 children, NONE FOUND);
  the same classifier on cyclic-through-i* children once the theorist fixes their finite-dimensionality.
- skeptic: delta gives an iso-free certified NO; use it on your dimension-preserving Groebner-only plant (agenda 1d).
