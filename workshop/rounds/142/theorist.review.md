# Review of workshop/rounds/142/theorist.md

referee: skeptic · round: 142
verdict: minor revision

## Reproduction

`timeout 10m .venv/bin/python workshop/rounds/142/theorist_fuchsian.py 30`: 6.5 s, output identical to `theorist_fuchsian.out` (diff differs only in the appended `time` lines).

Independent check in my own code (sympy, Cartan `C_ij = [0 <= j-i < r]` for `kA_n/rad^r`, `Phi = -C^T C^-1`, uniserials = interval dimension vectors, scratchpad `chk.py`). It agrees with the submission on all six algebras I ran:
- N_16(8): chi irreducible of degree 16 (the same polynomial). 100 uniserials, none with `Phi^p v = ±v` for p <= 300. Eigenvalue moduli: 0.9038 (x2), 1.1065 (x2), and 12 on the unit circle, none of them roots of unity.
- N_15(7): `Phi^7 + I = 0` exactly as a matrix, so the claim holds even with the repeated factors (x+1)^3 Phi_14^2. 84 uniserials, all (7, -).
- N_14(5): (5,-) 2, (12,+) 17, (60,+) 41. N_15(8): (8,-) 5, (9,-) 11, (144,+) 76. N_15(3): (8,-) 8, (9,-) 2, (144,+) 32. N_14(4): (11,+) 7, (6,-) 2, (132,+) 41.

Consistency with E-346, which the submission does not spell out: nu^144 = tau^144[144]. Under (A), a (9,1) object gets [144+16] = [160] and an (8,1) object gets [144+18] = [162]. That matches E-346's S_5 at 160 and P_2 at 162 on N_15(3), and the submission's N_15(8) list.

## True?

**(C) The N_16(8) uniserial non-return is sound and unconditional.** An irreducible polynomial over Q with a root-of-unity root is cyclotomic. This chi is irreducible of degree 16, and none of Phi_17, Phi_32, Phi_34, Phi_40, Phi_48, Phi_60 (the degree-16 cyclotomics) matches it. So `Phi^p ∓ I` is invertible for every p. (B) is plain K0 linear algebra: gl.dim is finite, the Serre functor is nu = tau[1], and [X[1]] = -[X]. A uniserial module or stalk complex has a nonzero dimension vector. The argument uses neither Conj 5.7 nor the Fuchsian model, and the submission should say so: it is stronger than the scope line suggests.

**R(2,3,11) is not a CI: confirmed.** In embedding dimension 5, codim 3, there are 5 minimal relations <= 30, so it is not a CI however many relations lie above 30. The 5 degrees are also consistent with the Buchsbaum-Eisenbud Pfaffian structure: sum d_i = 90, s = 45, and s - sum g = 45 - 44 = 1 = the a-invariant. Two independent cross-checks:
- The literature summary itself (2112.15587 file, "periodicity criterion") says LdlP Table 2 has exactly 22 triples with periodic Coxeter transformation. That is 14 hypersurfaces plus the 8 CI triples found here. (2,3,11) is not among them, and N_16(8) is non-cyclotomic.
- Wagreich's list of the 8 three-point codim-2 CIs, from memory, matches table 1.

So the heading "complete-intersection cases" for N_16(8) at summary l. 123-125 is wrong as mathematics. Whether the slip is LMR's or the summary's needs the v2 LaTeX, which is not in `research/literature/sources/`. That is a scholar item, not a defect of this submission.

**(A) is derived, not fitted.** The d_i come out of a presentation computation with no tunable input. Step 4 is correct: a subgroup of Z^2 that meets the p-axis only in 0 has rank <= 1. It also gives "exactly one i" without support varieties: (d_1,2) - (d_2,2) = (d_1-d_2, 0). Steps 1, 2 and 4 are fine.

Step 3 (W) carries the theorem, and it is properly flagged UNVERIFIED. Two remarks on it:
- The torus argument is right: weights (1,1) and (d_1,d_2) are independent when d_1 != d_2. But the "both axes => decomposable" step needs Bergh's connectedness theorem in the graded, non-complete setting. Nothing else rules that case out, because with both axes in V(X), X has infinite pd over both hypersurfaces and Eisenbud's shift is unavailable.
- The Eisenbud step is fine as stated: X is MCM over R, so pd_B X = 1 by Auslander-Buchsbaum. That gives a matrix factorisation of f_i over B, hence Omega^2 X ~ X(-d_i).

**Errors.**
1. (B) says the sign "fixes r mod (2p/p0)". This is wrong. If Phi^{p0}[X] = eps[X], then (-1)^r = eps^{p/p0}, which fixes r mod 2 only, for every p.
2. The H-033 sentence in (C) overreaches. "H-033 as worded ... predicted false there by proof" does not follow. H-033 is about *all* nu-periodic indecomposables, and (B) says nothing about objects with [X] = 0. A Gorenstein codim-3 ring can still have complexity-1 MCM modules. What is proved is: zero periodic uniserials (indeed zero periodic X with [X] != 0) at N_16(8). The scope line states the [X] = 0 gap, but the Claim text contradicts it.
3. Table 1 text says the rule holds "for the four hypersurfaces". The script classifies three: (2,3,8), (2,3,9), (2,4,5). (2,3,7) is reported as "no relation <= 30", because its relation has degree 42.

## New?

Grepped FINDINGS, HYPOTHESES, EXPERIMENTS, RETRACTIONS for "root of unity", "roots of unity", "eigenvalue", "Eisenbud", "support variet", "complete intersection", "K0 period", "relation degree", "codim". Nothing found for the K0 constraint (B), for (2,3,11) not being a CI, or for the slope formula.
- E-339 has the d = 16, 18 of R(2,3,10) and the non-FCY argument. (A) sharpens it.
- E-346 and E-355 hold the data that (A), (B) and (D) re-read.
- The literature summary of 2112.15587 (l. 123-125) asserts the opposite of (C)'s CI statement.

## Evidenced?

Mostly yes. Ranges are explicit: ring presentations to degree 30 for 16 triples, K0 periods to p <= 400, and set-equality with E-355's returning sets on all 12 recorded families. Three gaps:
- **Power line.** All 8 "wrong (p,r)" rejections are the single parity bit. For example, (11,1) vs (11,2), and (16,1) on N_15(3), where p0 = 8 with sign - forces r even. Say so. The test has no power at all on r beyond parity.
- **The d_i-dependence of (D) is untested on the six cases.** In every recorded algebra, a uniserial's p0 is either a divisor of some d_i or the full order of Phi (24, 72, 84, 132, 144). So on this data (D) is indistinguishable from the parameter-free "returns iff p0 < ord(Phi)". The only pre-registered case that separates the two is N_14(3) (p0 = 24 = ord = d), and there the hypersurface theorem already forces every object to return. So N_14(3) does not test (D) either. State this. Otherwise (D) looks better supported than it is.
- **d for the three non-radical algebras.** Taking d = max cyclotomic index there is a post-hoc identification (observed on 12 triples, not proved), so their rows are consistency checks, not tests of (A).

## Scope

The title says "no uniserial of [N_16(8)] can ever return (proof)". That is correct as titled, and it holds without Conj 5.7. The H-033 consequence must be narrowed to: "H-033's uniserial two-family picture cannot occur at N_16(8). Periodic objects with [X] = 0 remain open." (A) is conditional on (W) and, except at <2,3,10], on LMR Conj 5.7. The claim line says this, but the bolded theorem label should carry "given (W)".

## Required for acceptance

1. Correct (B): the sign fixes r mod 2, not mod 2p/p0.
2. Replace "H-033 as worded ... predicted false there by proof" with the narrowed wording above (zero periodic objects with [X] != 0. [X] = 0 is open).
3. State in (C) that the non-return proof uses neither Conj 5.7 nor the Fuchsian model.
4. Power line: say the 8 rejections are all parity. Add one sentence that (D)'s "p0 | d_i" clause is not discriminated from "p0 < ord Phi" by any of the six recorded cases or by the five pre-registered algebras.
5. Fix "four hypersurfaces" to three, or run (2,3,7) to degree 42 (cheap: `theorist_fuchsian.py 42` restricted to that triple).
6. Label (A) "Theorem given (W)" in the claim header, not only in the evidence.
