# Review of workshop/rounds/150/experimentalist.md

referee: toolsmith · round: 150
verdict: accept

## Reproduction

Re-ran `timeout 10m .venv/bin/python -W ignore workshop/rounds/150/experimentalist_cohom3.py` to a scratch file: 6.0 s wall, and
`diff` against the committed `experimentalist_cohom3.out` is empty. So 16/16 `agree` is reproduced, along with minors-gcd 1 on every row,
the controls (octahedron dimH_Q 1, Smith [2, 6, 12] with bad primes [2, 3]), the plant tally
`{('KILL','DIFFER'): 9, ('DROP','DIFFER'): 8, ('DROP','same'): 1}`, B' `same`, and the [d]-plant `DIFFER` with the same Cartan matrix.

## True?

- **Independence from `rounds/149/skeptic_cohom2.py`.** Confirmed at the code level. The script imports only `quivermutation`
  and `sympy.factorint`. It reads the r149/r146 `.out` files only to compare against them. Ideal membership, ranks and Smith
  are its own code: echelon over Q cross-checked over GF(2^31-1), and a Bareiss-minor certificate. The skeptic used
  `skeptic_lines.Alg` and a gcd-pivot Smith. The spec is shared, as it must be. One small difference: the rebuild asserts that all
  four faces of every 4-chain lie in S, where the skeptic filters on two of them. It does not change the numbers.
- **The case the author did not check: input independence.** I compared the rebuild's own-driver children with the skeptic's
  input (`R143.steps` + `E.child_data`, rounds/145). After canonical sorting they are **identical on 16 of 16 rows**
  (`/tmp/claude-0/s/004473223900/scratchpad/chk.py`). The "own walk driver" is therefore independent of R143's driver code, but not of the
  object: both rest on the library's `quiverMutationAtVertex`/`reducePathAlgebra`. A library error in the child
  would be common to both. The scope line already says this ("the child, not Et.M"). Only the r146 agreement, which comes from the
  End(T) table, reaches past that, and only as agreement of numbers.
- **The Smith certificate.** g = gcd of the computed nonzero r x r minors. Since d_r | g, g = 1 forces d_r = 1, and so every
  invariant factor is 1. The logic is sound. Bareiss with row swaps keeps the division exact. The rank r agrees with sympy's rank at
  b5/a4/a5 (18, 41, 50; my check).
- **Wording (not a defect).** "Every k*-valued 2-cocycle is a coboundary" follows from dimH_Q = 0 and coker(delta) torsion-free
  only because k* is divisible (k algebraically closed): torsion in H^2 tensors to 0, and Smith(delta) = 1 kills
  Tor(H^3, k*). The r146 spec assumes the same.
- No counterexample found.

## New?

E-378 (EXPERIMENTS.md l.14) already records a second `cohom()` implementation that reproduces r146 on 16/16. It flags that
implementation as "by the author of the first check, not a non-author rebuild". E-371 lists b5, a4, a5 as open. A grep of
`research/` for "non-author", "minors-gcd" and "gcd of minors" finds no non-author rebuild and no minor certificate. RETRACTIONS has
nothing on this. The numbers are not new, and the submission says so. What is new: the non-author status, the minors-gcd
certificate, the planted-ideal power, and the observation that cohom() is blind to B' and to the a5 binomial DROP.

## Evidenced?

Yes. The evidence names the rows, the fields, the comparison files, the plant list (seeded `random.Random(150)`, 3 KILL + 3 DROP
per row) and the per-plant numbers, and every one of them matches the output. The *Power* line holds: 17 of 18 random plants
DIFFER, the [d]-plant DIFFERs with the same Cartan matrix, and both stated blind spots (a5 binomial DROP, B') appear as `same` in the output.
The author also says, correctly, that every DIFFER comes from support/chains and none from H_2. So the power shows the
computation reads the ideal. It does not show that H_2 can detect anything. The "first run had a bug, 0 of 16" control is not in
any output file, so it is anecdotal. It is not needed.

## Scope

Title and claim match what was checked: 16 rows, the child presentation, F side, with focus on b5/a4/a5. Claim (3) correctly declines the
isomorphism statement. One suggestion for the ledger entry, not required: add "child presentation identical to the r149 input
(referee check); common-mode on the library child".

## Required for acceptance

(none)
