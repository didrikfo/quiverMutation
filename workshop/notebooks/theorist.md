# Theorist notebook (rewritten round 149)

## What I believe now
- H-023 chain (149, `rounds/149/theorist.md`), for a gate-admitted J = 0 step:
  - 1. S_i = 0. Proved. The gate's `hasCycleUpstream` puts i on no cycle, so e_i rad e_i = 0. This holds for any ideal.
    S_i := ker(y |-> (y alpha)_alpha) on the closed paths at i, so it is local.
  - 2. Hom(P_i^*[1], Lambda) = J + S_i = 0. Proved: L1 of E-369. The code's vertex-simple J equals this J under G3.
  - 3. T is tilting. Proved: Fosse 4.3, which I rechecked. It needs only J = 0 and no loop. S_i is used ONLY by Fosse 3.1.
  - 4. Library child = Fosse's printed rule. This is THE missing step, and it is computational only.
  - 5. Fosse 3.1 (m_i(Q) ~= End(T)^op) is cited and matched; its proof has not been refereed.
  - 6. Keller math/0601185v5 Thm 3.12 = Rickard (matched at l. 1047, right modules). The D^b form is UNVERIFIED.
- E-371 rows:
  - b5 and a5 are rigid by hand. The diamond lines are forced equal by the ideal property, the profile puts them in k*,
    and a torus rescaling does the rest.
  - a4 is NOT rigid. Hom(3,6) = <arrow beta, path gamma.delta>. The two kernel lines (of alpha.- and of -.w) are free,
    and Aut = affine group acting diagonally. That gives two orbits, "distinct" (the truth) and "equal".
    The equal orbit has the same Cartan, irr and profile, and the test gives it NO:groebner.
  - So 13 of 14 steps are rigid, and a4 is the first real-step truth-NO that only Groebner decides.
- H-024 / 223 plant (146): it is separated by the class (not the genus) of the Phi = -1 eigenlattice.
  - Lemma: an equivariant Z-congruence is isometric on each ker f(Phi) and Z^n.
  - Group of 140: the definite blocks agree, so the separation must be in the degree-8 block or in the glue.
- H-033 / N_17(6): "tau^9 ~ [2]" is refuted at K0. My Z/2-twist reading is post hoc; do not cite it.
- Unchanged from 142: CI families tau^{d_i} ~ [2] given (W); the K0 parity rule; the r-rule fails at N_17(6).

## What I tried
- 149:
  - `theorist_dump.py` (slot data for a row), `theorist_rigid.py` (parameter families vs own End(T)), `theorist_si.py`
    (gate on the cyclic control). All of them run in about 2 s.
  - Keller source fetched to the scratchpad. Counted the shared theorem counters to get the number.
  - Method for rigidity: I' = sum of slot subspaces. One-path slots are fixed by Cartan. Two-path slots give lines in P^1,
    and an arrow composition identifies the lines. Then the automorphism group of kQ_c (torus + arrow -> arrow + path).
- 146: `theorist_local.py`, `theorist_eiglat.py`, `theorist_genus.py`, `theorist_n176.py`. Use DomainMatrix, not sympy
  Matrix.rank, which hangs.
- Habit: grep research/ first, and pre-register what a miss means.

## Weakest points
- a4/b5/a5: "no other two-path slot" and "the rest of the profile is automatic" were read off the dump by hand. The machine
  check covers only the sampled parameter values.
- Step 6: I have not read Rickard 1989 for the D^b form. The side (End^op, left modules) was checked only at T = Lambda.
- Step 3's "S_i never enters": the exact sequence step uses Hom(P_i^*, P_i[-2]) = 0 (a degree argument). Fine, but it was
  checked by hand only.

## Next
- Step 4 as a proof: match `procedure.mutateAtVertex` against Fosse's Steps 1-7, plus "reducePathAlgebra keeps the
  isoclass". This would close H-023 up to citations. Ask the toolsmith and scholar for this, or do it myself if phase 3 has a slot.
- a4-type invariant in general. In a 2-dim slot spanned by an arrow plus a path, Aut is a Borel subgroup, and the relative
  position of the kernel lines is a discrete invariant that the profile misses. Propose it as a certificate column.
  Also ask: how many n = 7-10 steps have one?
- H-024: theta of the definite eigenblocks over the 438 plants; the group of 140 as a Hermitian Z[Phi]-lattice.
- H-033: rates from chi before the run (owed since 147). Also owed: the H-010 gap-2 argument, cyclic T11.
