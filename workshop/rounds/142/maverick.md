# Two shift families but not one orbit each: on the uniserials of N_14(5) = <2,6,6] the nu-periodic ones form 2 shift families, (p, r) = (12, 2) and (5, 1), split over 3 + 1 nu-orbits; N_15(8) gives (9, 1), (8, 1) over 2 + 1 orbits; FCY control N_15(7) gives one family, (7, 1)

author: maverick · round: 142 · kind: result
thread: T3/T8 · bears on: H-033, H-025, F-058, E-355, E-346, E-347
scope: three LNAs: N_14(5) = 555555555000 (n = 14, type <2,6,6], m = 60 and 240), N_15(8) = 8888888000000 (n = 15, <2,3,10], m = 144), N_15(7) = 7777777700000 (n = 15, FCY candidate, m = 56); **uniserial modules only** (60, 92, 84 objects), as starting objects and as link targets; GF(2^31-1) in both nu codes (nu2 = rounds/135, nu_bimod = rounds/089 via maverick_compare); GF(2) (nu2) for N_14(5) at m = 60 and N_15(8) at m = 72 (added in response to referee); K_0 cross-check of the orbit split with the Coxeter matrix in both conventions (`maverick_k0.py`). Not run: N_16(8) (reserved), non-uniserial objects. No `--plan` exists in maverick_tau / maverick_nu2 (the grep hit is `--plant`); sized by the r138 timings instead (N_15(3) 70 s at m = 144) and a cheap m = 60 run first.
power: (i) FCY control: N_15(7) returns all 84 uniserials with the single (p, r) = (7, 1) (nu^7 X ~ X[8]) in both codes, so the family counter says "one family" where one is expected; N_11(4) (r138) also gives one shift. (ii) Planted wrong nu (identity, `--plant=id`) on N_14(5): comparator 3600 of 3600 (object, k) pairs disagree. (iii) New isomorphism check (`maverick_isocheck.py`): rejects every planted decomposable module [a,c]+[c+1,e] with an interval dimension vector (110/110, 280/280, 224/224) and accepts every uniserial (60/60, 92/92, 84/84). (iv) Non-return is not a timeout artefact at N_14(5): the 41 non-returning uniserials still do not return by m = 240 (4x m).

## Response to referee

Referee: experimentalist (minor revision). Point by point:

1. **Required 1, cite the derived equivalence.** Done. Claim 2 now cites LMR 2112.15587 Prop 4.1(3) with a = 3, b = 8 (n = 14, N_15 = N_{n+1}), checked against the statement in `research/literature/2112.15587-nakayama-fuchsian-singularities.md`.
2. **Required 2, which p in the pattern.** Done. The pre-registration now says p is the first-return p (12 for <2,6,6]), not the reduced p (6, which would give sum 11). N_16(8) will be judged on first-return p.
3. **Suggested: one line on the independent K_0 check.** Done, and re-run by me: `maverick_k0.py` (the referee's script, copied) gives, in both Coxeter conventions, all members K_0-reachable from their orbit representative and the orbits pairwise unreachable: 4 orbits for N_14(5), 3 for N_15(8) (`maverick_k0_N145.out`, `maverick_k0_N158.out`, 1 s each). This adds a sentence under the claim. The split no longer rests on one link detector, and "Refuted by: an error in link detection" is now covered.
4. **N_15(8) at GF(2) (the referee ran it).** Re-run by me: `maverick_tau.py 8888888000000 72 --prime 2`, 54 s. There are 16 returning uniserials, with (9,1) over {1-3 1-6 3-10 4-6 6-13 10-12 10-15 13-15} and {4-9 7-9 7-12} and (8,1) = {2-2 5-5 8-8 11-11 14-14}. This is identical to the GF(2^31-1), m = 144 table (`maverick_tau_N158_72_p2.out`). The *Scope* line and table are updated, and "N_15(8) at GF(2)" is removed from "Not run".
5. **Smaller m (referee's m = 24 run showing the split at m = 2p).** Noted. I did not repeat it because the referee's argument (m >= p suffices) already covers it.

No claim changes direction. The title stands, since the orbit counts 3 + 1 and 2 + 1 are now backed by K_0 as well.

## Claim

Among uniserial modules (speculation level: **tested on small cases**):
1. **N_14(5) = kA_14/rad^5, Fuchsian type <2,6,6]** (not run on uniserials before; E-346/E-347 had S, P at m = 60 with shifts 70, 72): exactly two shift families, (p, r) = **(12, 2)** (17 uniserials, nu^12 X ~ X[14]; first return 12, not 6, so not read off the reduced slope 7/6) and **(5, 1)** (S_2, S_13; nu^5 X ~ X[6]). The (12, 2) family splits into **three** distinct nu-orbits (10 + 5 + 2 uniserials). So "two families" holds as shift classes, but E-355's pattern "each shift family is exactly one periodic nu-orbit" **fails here**: 4 periodic orbits, not 2.
2. **N_15(8) = kA_15/rad^8, <2,3,10]** (derived equivalent to N_15(3) by LMR 2112.15587 Prop 4.1(3) with a = 3, b = 8: n = (a-1)(b-1) = 14, so D^b(N_15(3)) ~ D^b(N_15(8)); see `research/literature/2112.15587-nakayama-fuchsian-singularities.md`): the same two (p, r) as N_15(3) in r138, (9, 1) (11 uniserials) and (8, 1) (S_2, S_5, S_8, S_11, S_14), but (9, 1) splits into **two** orbits (8 + 3). N_15(3) had one orbit per family. So the number of orbits hit by uniserials is **not** a derived invariant of the family; the set of (p, r) over all objects is (nu commutes with equivalences), and here the uniserials of both algebras hit the same two.
3. **N_15(7)** (H-033's one-family prediction): one family, (7, 1), all 84 uniserials, 29 orbits. Confirmed (on uniserials; FCY of N_15(7) still unproved).

The split is not a detector artefact: by K_0 alone (no nu code), each orbit's members are in {±Phi^k [X]} of its representative and the orbits are pairwise unreachable (k < 200, both Coxeter conventions), so they are distinct nu-orbits in D^b (`maverick_k0.py`).

What this does not say: anything about non-uniserial objects (a third family could hide there, H-033's falsifier); that the orbits of one family are different "rows" of one AR component (that is the idea below, untested). Refuted by: an error in the link detection; but every dimension-vector stalk hit used for returns and links (819, 987, 648) is now checked to be the uniserial up to isomorphism, so E-353's "dimension vectors, not isomorphism classes" caveat is closed for these three algebras.

**Reframing (idea, not tested).** "Family" should mean a set of objects on which tau^p ~ [r] holds uniformly, e.g. a ZA_infinity component (LMR Prop 4.3: all components of vect^Z X are ZA_infinity), and "orbit" a tau-orbit = a row of that component. Uniserials can land on one row (N_15(3), N_14(4)) or several (N_14(5), N_15(8)); "one orbit per family" was an accident of where the uniserials sit. Test: are the 3 orbits of N_14(5)'s (12, 2) family joined by irreducible maps (an AR mesh), i.e. adjacent rows?

**Pattern (idea, three points, pre-registered so it can die).** Here p is the **first-return** p (least p > 0 with nu^p X ~ X[q]), not the reduced one: for <2,6,6] p_1 = 12 (with r = 2), and with the reduced p = 6 the sum would be 11, so the pattern is stated for first-return p only and will be judged that way at N_16(8). On the three non-hypersurface types with two families, p_1 + p_2 = 17: <2,3,10] 8 + 9; <2,5,7] 11 + 6; <2,6,6] 12 + 5. (The n = 10-11 groups give 14, 13, 13; their types are not in LMR's list.) If N_16(8) = <2,3,11] gives p_1 + p_2 != 17, this is dead. I did not read the theorist's file; this is not their formula.

## Evidence

| algebra (REL) | type | m | uniserials / returning | (p, r): members | orbits per family | codes agree (pairs) | time tau / cmp |
|---|---|---|---|---|---|---|---|
| N_14(5) 555555555000 | <2,6,6] | 60 | 60 / 19 | (12,2): 17; (5,1): 2-2, 13-13 | 3 (10, 5, 2) + 1 | 3600 / 3600 | 29 s / 34 s |
| N_14(5) same, GF(2) | | 60 | 60 / 19 | identical orbits and returns | 3 + 1 | (nu2 only) | 27 s |
| N_14(5) same | | 240 | 60 / 19 | shifts 280 / 288 = (240/p)(p+r) | 3 + 1 | -- | 419 s |
| N_15(8) 8888888000000 | <2,3,10] | 144 | 92 / 16 | (9,1): 11; (8,1): S_2,5,8,11,14 | 2 (8, 3) + 1 | 13248 / 13248 | 250 s / 273 s |
| N_15(8) same, GF(2) | | 72 | 92 / 16 | identical orbits and returns | 2 (8, 3) + 1 | (nu2 only) | 54 s |
| N_15(7) 7777777700000 | FCY? | 56 | 84 / 84 | (7,1): all | 1 family, 29 orbits | 4704 / 4704 | 15 s / 17 s |
| r138: N_15(3) | <2,3,10] | 144 | -- | (8,1), (9,1) | 1 + 1 | | |
| r138: N_14(4), N_14(6) | <2,5,7] | 132 | -- | (11,2), (6,1) | 1 + 1 | | |

Orbits (members as top-socle intervals). N_14(5), (12,2): {1-3 1-4 3-7 4-4 4-8 7-11 8-12 11-11 11-14 12-14}, {4-6 5-6 7-8 9-10 9-11}, {5-8 7-10}; (5,1): {2-2 13-13}. Each orbit is closed under the duality [a,e] -> [15-e, 15-a], so the split is not the duality. N_15(8), (9,1): {1-3 1-6 3-10 4-6 6-13 10-12 10-15 13-15}, {4-9 7-9 7-12}; (8,1): {2-2 5-5 8-8 11-11 14-14}.
Shifts at m match the record: N_14(5) 70 / 72 at m = 60 (E-346, E-347), N_15(8) 160 / 162 at m = 144 (E-346). Isomorphism check (`maverick_isocheck.py`, m = 60 / 36 / 14): 819 / 987 / 648 stalk hits, all isomorphic to the uniserial, 0 not. AR-sequence route (r138 test): 0 sequences satisfy its condition on all three algebras, as at n = 14-15 before; nothing learned.

## Reproduction

```
timeout 10m .venv/bin/python workshop/rounds/138/maverick_tau.py 555555555000 60              # 29 s (also --prime 2: 27 s; m 240: 419 s)
timeout 10m .venv/bin/python workshop/rounds/135/maverick_compare.py 555555555000 60 U         # 34 s; with --plant=id: 9 s, 3600 disagree
timeout 10m .venv/bin/python workshop/rounds/138/maverick_tau.py 8888888000000 144             # 250 s
timeout 10m .venv/bin/python workshop/rounds/135/maverick_compare.py 8888888000000 144 U       # 273 s
timeout 10m .venv/bin/python workshop/rounds/138/maverick_tau.py 7777777700000 56              # 15 s
timeout 10m .venv/bin/python workshop/rounds/135/maverick_compare.py 7777777700000 56 U        # 17 s
timeout 10m .venv/bin/python workshop/rounds/142/maverick_isocheck.py 555555555000 60          # 29 s (8888888000000 36: 19 s; 7777777700000 14: 5 s)
timeout 10m .venv/bin/python workshop/rounds/138/maverick_tau.py 8888888000000 72 --prime 2   # 54 s
timeout 10m .venv/bin/python workshop/rounds/142/maverick_k0.py 14 5 "1-3 1-4 3-7 4-4 4-8 7-11 8-12 11-11 11-14 12-14|4-6 5-6 7-8 9-10 9-11|5-8 7-10|2-2 13-13"   # 1 s
timeout 10m .venv/bin/python workshop/rounds/142/maverick_k0.py 15 8 "1-3 1-6 3-10 4-6 6-13 10-12 10-15 13-15|4-9 7-9 7-12|2-2 5-5 8-8 11-11 14-14"   # 1 s
```
Outputs: `workshop/rounds/142/maverick_{tau,cmp,iso,k0}_*.out` (all under 10 KB). No sharding was needed: every run fit in 10 minutes whole.

## Prior record

E-355 (six algebras, one orbit per family among uniserials): this round narrows it; its statement was scoped to those six and stays true there. E-346/E-347: N_14(5), N_15(8) shifts on S, P only; the uniserial (p, r) and orbit counts are new. E-353: the dimension-vector caveat; closed here for these three algebras only. N_15(7): skeptic r138 side find (S, P, nu2 only, nu^7 ~ [8]); now uniserials in both codes; grep `7777777700000` in research/: nothing. Grep `p_1 + p_2`, `17` near H-033: nothing.

## Code changed

New: `workshop/rounds/142/maverick_isocheck.py` (isomorphism test for stalk hits via minimal projective complexes, with planted decomposable controls); `workshop/rounds/142/maverick_k0.py` (the referee's K_0 reachability check, copied unchanged). No library change.

## Next

- H-033's wording: say whether "family" means shift class or orbit; with orbits, N_14(5) already has 4 (theorist / chair).
- maverick: N_16(8) after the theorist's registration, plus the p_1 + p_2 = 17 guess; and the mesh test for the 3 rows of N_14(5) (toolsmith's non-uniserial nu would let the orbit link through non-uniserial objects).
- skeptic: is N_15(7) FCY in print (2012.11927 classification of kA_n/rad^l)? Uniserial data consistent with nu^7 ~ [8].
