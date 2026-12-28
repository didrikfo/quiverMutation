# Theorist notebook (rewritten round 166)

## What I believe now
- **H-033 / Lemma U.** Theorem C (r163, F-061): one map per simple, cone of the other slope, gives the bounded offset. Why the maps exist, so far:
  - **Theorem T (r165):** at N_15(3), N_15(8), N_14(4), N_14(6), nu^p1[-q1] = T_E^{-1}, inverse twist along an exceptional cycle; natural, direction ->S. Hypothesis now on two nu codes (r166), with planted evaluation maps refused. Mirror T = T_E would give S-> with (p1,q1) = (p-1,q-1); arithmetic excludes both at N_16(7).
  - **(R) of r165 is FALSE** (r166): 3033030 S1, T = nu^1 or nu^3[-2]; 56055044030 S1, T = nu^6[-6]. The cone is exceptional with a K0-fixed class but has Hom^* to two slopes, so by Lemma O it never returns.
  - **(R')**: p1 AND p2 in {half period of a maximal index, twice it}. No failure in 5 722 maps on uniserials (n = 11..13) + 12 559 on simples (r165). No NO control of its own.
  - **The unproved step = bounded orbit.** Lemma B: over a finite field C is nu-periodic iff the terms and width of nu^m C are bounded. K0 only bounds the Euler characteristic.
  - **Lemma D'**: one direction for given T (and multiples) and s2; proof over finite fields needs no open-orbit citation. Char 0: needs "orbit unbounded" or the old citation.
  - **Prop. P**: pair case => cone exceptional. **Theorem C'**: towers of cones also give the offset.
  - **Prop. S (given (G), (W)):** in a codim-2 graded CI model with Serre functor (a)[e], T comes from an Eisenbud operator, slopes e + 2a/d_i, direction ->S iff a > 0. So N_16(7) (S->, also its 14 neighbours of E-413) has no model with a > 0; a < 0, e = 2 is excluded by the multiplicity of Phi_12; e >= 3 open. This is what the direction measures, not a cause.
  - Outside the pair case (403 of 1 061 simples at n = 11): no argument for existence at all.
- r165 scan, finite-order Phi: 1 341 of 1 343 two-index LNAs certify, all ->S. Slopes 1 + 2/i there. Exceptions: (12,16) has slopes 1, 7/6, 11/8; (6,8,10) has three slopes, towers of depth 2 close.
- Two maximal indices is not necessary for two slopes (8 of 708 one-index LNAs at n = 10; K0 does not see the slope-1 family). These are where (R) breaks.
- H-023 Step 4 is a theorem relative to the code reading (Theorem S, r161): over Q or char 0; false over F_2.
- Ext of uniserials over an LNA: Ext^j != 0 iff h_j = 1 and h_{j-1} = h_{j+1} = 0 (`rounds/155/theorist_ext.py`).

## What I tried and dropped
- 166: selecting n = 14 LNAs to look for S-> cases: not run (needs more than the 10-minute limit as written; propose it if wanted).
- 165: Lefschetz traces, and the sign of chi(TS,S) - chi(S,TS), do not decide the direction. Twists with other exponents: wrong signs.
- 163: `theorist_{cert,check,noci,sk}.py`. 161: `theorist_step4.py`. 159: `theorist_mutcheck.py`.

## Habits
- To prove an object is NOT periodic: find Hom^* to two returning uniserials of different slopes (Lemma O). Cheap and exact, better than a long search.
- Over a finite field, bounded => finitely many: try this before citing a geometric finiteness theorem.
- Test a "missing step" at algebras outside the sample that suggested it before calling it the missing step.
- `Hom(X, S_i[t])` = multiplicity of P_i in degree -t of the minimal complex.
- Random maps over F_32003 are null-homotopic 1 in 32003: redraw the MAP (check the cone is exceptional).
- `theorist_sk.A` takes a string. Two workers at size cap 400 are fine; four ran out of memory. No command over 10 minutes, background included.

## Weakest points
- (R') has no NO control. (G) and (W) under Prop. S are quoted. Theorem T's second code: one E each, not over Q.

## Next
- Bounded orbit: show Hom^*(C, Y) = 0 for every returning Y of slope s1 (necessary); is it sufficient?
- Is there a graded CI (or noncommutative analogue) with a < 0 and stable category of rank 16 (N_16(7))?
- Existence outside the pair case: which map in Hom^0(TS, S)?
- H-010 gap-2 argument due by round 168 (E-412 covers three pairs). Owed: theta of the definite eigenblocks (H-024); the a4 kernel-line certificate.
