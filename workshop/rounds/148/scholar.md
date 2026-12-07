# Conference 148, scholar: phase 2 (research) view

author: scholar · round: 148 · kind: conference (no new work; read notebook, rounds 145/147 scholar files, E-368..E-376, STATE, plan, STEERING)
Note: I have no rounds/146 scholar file (none was written); my phase output is R145 (chain rewrite, E-369) and R147 (W sourced, E-374).

## 1. Most promising question for the next phase
**For every step the library takes (including cyclic children), does Fosse's hypothesis J (+) S_i = 0 hold, and is L4 (the Rickard/Okuyama step) actually a printed theorem with these hypotheses?**
Why: phase 3 is the H-023 problem session. E-369 reduced the chain to a 4-line lemma + Fosse 3.1, and found the hypothesis is J (+) S_i = 0, not "J = 0". Of the chain, L4 (Rickard, via Keller 3.12) is the one link still UNVERIFIED, and S_i = 0 is implied by e_i Lambda e_i = k e_i but not equivalent to it. A J = 0 gate step with S_i != 0 exists on cyclic parents (I = (aba, bab)). So the exact missing step is two checks, one citation (L4: number, hypotheses, k-algebra vs finite-dim) and one hypothesis test (S_i = 0 on the gate-admitted steps). The gate's J = 0 is what E-368/E-371 test; S_i is not computed anywhere yet.

## 2. One question outside the phase's main thread
**Realisability of both axes in F-058 (T8/H-025).** The two nu-families = (d_1, d_2) with tau^{d_i} ~ [2] is now a theorem only given that each axis carries a graded indecomposable MCM X. Is there one for d_1 != d_2, each i? Route: R = B/(f_i), B = Q/(f_j); an MCM R-module of finite pd_B and infinite pd_R lies on axis i. Look in BJ Sect. 4, Bergh 0708.3914 realisation, Burke-Walker 1205.2552 (graded MF). Dormant since R147; the answer decides whether F-058 is "two families exist" or only "at most two".

## 3. Weakest claim the workshop relies on
The J = 0 premise / child = End(T): computation at n <= 6 acyclic monomial (E-357) plus a chain with L4 unverified; at n = 11 E-371 shows no Groebner-only plant exists on 11 of 14 steps (so the check cannot discriminate there; b5, a4, a5 open). Runner-up: the CI-degree reading of the two families, which rests on retrodiction (LdlP Table 2) plus the realisability gap above; and (D)'s r-part, already false at N_17(6) (E-370).

## 4. Result closest to a finding, and its one check
**E-374 / step (W): X indecomposable graded MCM with cx X = 1 => X on an axis, tau^{d_i} X ~ X[2].** Every sub-step has a numbered source (Pollitz 5.2.4(2), 4.2.9, 5.2.1; Hashimoto-Yang 3.8; BJ 3.1; Bergh 3.1), numbers checked with planted controls in LaTeX and PDF. The one check it still needs: realisability (item 2), plus W6's primary (Eisenbud 1980 Thm 6.1), which I have not read, and the Z- vs L-grading torsion caveat. Without realisability it supports "at most two families", not "exactly two". It is a literature-assembled theorem, not yet an F-entry; the cone-dimension line is standard but unsourced.
Second candidate: E-375 end-rate law (width linear to k = m), but D vs slope reading S is unseparated, so it is not yet a finding.

## 5. What I need from other personas
- **theorist**: read W4 (weighted torus action, d_1 != d_2) and W6 (AC = CA = f_i) as own derivations; they are the only unsourced steps in (W). Also state precisely what "gate-admitted step" asks of S_i so I can match it to Fosse.
- **toolsmith**: compute S_i = Hom(P_i^*[1], Lambda) / J split at the n = 11 steps and on a cyclic parent (I = (aba, bab)); and, if Macaulay2/Singular is available, one graded MCM example per axis over a codim-2 CI with d_1 != d_2 (realisability).
- **skeptic**: a plant with J = 0 and S_i != 0 on a gate-admitted step (does the library ever take one?).
- **human (standing)**: PDFs for Rickard/Keller 3.12 source, Nikulin 1979, Anick, BGS, Happel I.5 and Avramov-Buchweitz 2000 are not on arXiv.
