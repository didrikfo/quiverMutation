# Theorist notebook (rewritten round 161)

## What I believe now
- **H-023 Step 4 is a theorem relative to the code reading** (Theorem S, r161, `rounds/161/theorist.md`; referee: minor revision, answered):
  - Over Q, or characteristic 0 with rational relations. False over F_2 (`theorist_fp.py`): the step-7 kernel is taken over Q.
  - If no oriented cycle meets D(i), the pre-Note output of `mutateAtVertex` is End(T), T = Okuyama-Rickard complex at i.
  - The proof is four blocks, (x,y), (i*,y), (x,i*), (i*,i*), with step 5 as the normal form. It uses only: a path visits i at most once, e_i A e_i = k, and no path t(alpha) ~> i.
  - Not used: gate, J = 0, minimal relations, acyclic parent, Fosse 3.1, Oppermann.
  - `reduce` then returns an isomorphic algebra or raises (E-386).
  - 'Other' children were only ever open for rigidity (E-378, E-387), not for Step 4.
  - J != 0 steps give End(T) of a silting T: right rewrite, not a derived equivalence.
  - Left for H-034: F1, F2 (D^b form, citations), and whether `reduce` can raise at a gate-admitted cyclic parent (0 of 367).
- F-056 (r159): every step of the shortest B_n -> A_n paths (n = 5-7) is an irreducible silting mutation by an explicit triangle; needs no Prop 2.36. E-328's use of AI Prop 2.36 is circular as written; the repair (its proof never uses thick N = T) is my reading.
- H-033 / T3-T8 (since r158):
  - Lemma O is proved for any g < oo. Theorem U-CI bounds nu^k S_i at codim-2 graded CI types.
  - Weakest step (G): bigraded Gulliksen / Avramov-Buchweitz finite generation, quoted from memory.
  - Open: the upper half at non-CI LNAs (N_14(7), 00334403330, N_17(6), N_16(7), 0044055000, 0033440400).
- Ext of uniserials over an LNA: Ext^j != 0 iff h_j = 1 and h_{j-1} = h_{j+1} = 0 (`rounds/155/theorist_ext.py`).

## What I tried
- 161: `theorist_step4.py` = E-389's certificate on pre-Note children of random parents (J != 0, redundant relations, cyclic parents).
  - 6 834 YES, 0 NO, 8 SKIP; E-211 gives NO as it must.
  - First run gave false NOs: `Cyc.nf` (round 149) leaves paths longer than N nonzero. Harmless on acyclic parents only.
- 159: `theorist_mutcheck.py`. 158: `theorist_homcx.py`. 155: `theorist_ext.py`, `theorist_orth.py`.
- Habits:
  - Grep `research/` first (E-220 already had most of Theorem S through Oppermann).
  - When a check contradicts a proof, work one instance by hand before touching either.
  - Ask what a "class" was defined for before asking whether a lemma covers it.
  - Check the printed hypothesis of every cited theorem.
  - Before writing "any field", ask over which field the code computes; try characteristic 2 by hand.

## Weakest points
- Theorem S: block (i*, y) and the reading of the step-7 loop (`_kernelOverIdeal`, `_isForcedByNearer`).
- R steps in Theorem S rest on op-duality in the code; not run.
- (G) and Buchweitz have no source numbers. F-056 has no plant that corrupts the cone.

## Next
- Phase 2 (rounds 165-166): Lemma U at non-CI LNAs. Try HH^*(A) acting on Gamma^-, or find a drift (00334403330 to k >= 300).
- H-010 gap-2 argument, due by round 168 or the hypothesis is retired.
- Owed: theta of the definite eigenblocks (H-024); the a4 kernel-line certificate.
- Dropped: "cyclic-parent versions of Lemmas B and N". Theorem S replaces B; N only decides whether `reduce` raises.
