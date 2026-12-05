# Review of workshop/rounds/146/theorist.md

referee: skeptic · round: 146
verdict: minor revision

## Reproduction

All six commands re-run. Outputs match the recorded `.out` files line for line, ignoring timings.

| command | time (mine) | match |
|---|---|---|
| `theorist_local.py plant 6 4` | 9 min 9 s (run alongside `qs`) | same: Z_2 YES (mod 2^3, e = 1, same c), Z_3 YES (smooth), 126 / 7 776 |
| `theorist_local.py qs` | 9 min 16 s (run alongside `plant`) | same: Z_2 YES, 0 solutions mod 3 |
| `theorist_local.py yes 6 4` | about 3 min | same |
| `theorist_eiglat.py`, `theorist_genus.py`, `theorist_n176.py` | 4 s together | same |

Run concurrently, the two long runs used about 9 of the 10 allowed minutes. The stated 160-170 s holds only when each runs alone. Say so next to the commands.

Independent checks, written without the author's code (`scratchpad/indep.py`, sympy only):
- det C_a = det C_b = 1.
- Under both Coxeter conventions, -C^-T C and -C^-1 C^T, dim ker(Phi + 1) = dim ker(Phi + 1)^3 = 3. So Phi is semisimple on the block, Phi = -1 on K, and the symmetry argument applies.
- The saturated kernel bases give exactly the two printed ternaries. Both are symmetric, positive definite and of determinant 19.
- The least eigenvalue of A is 1, so every v with v^T A v = 1 has |v| <= 1, and an exhaustive search over the box [-6, 6]^3 finds none. B represents 1 at e_3. So A and B are **not isometric**: this is proved, not inferred from a theta series.
- Genus: M^T A M = 9B with det M = 27, both checked by hand.
- 2-adic certificate (checked with the author's basis of L): R(c) Phi_b = Phi_a R(c), det R(c) is odd, the residual R^T C_a R - C_b has 2-adic valuation exactly 3, and e = 1.

## True?

**Claim (2) is true.** The lemma is right: R^T C_a R = C_b gives Phi_b = R^-1 Phi_a R under either convention, so R carries ker f(Phi_b) onto ker f(Phi_a) as an isometry of C. The two eigenlattices differ in minimum, 2 against 1. **E-366 (3)'s NO is therefore exact and elementary.** The Newton-Hensel step in (1) is also correct as stated: v(f) >= 2e + 1, and the invariant factors are taken in a saturated W_b, so the Smith form is the one into W_b. The genus statement also holds. M/3 lies in GL_3(Z_p) for every p not equal to 3, and at p = 3 both forms are unimodular with the same determinant.

Errors:

1. **The N_17(6) side note gets the sign wrong, and the true result is stronger than the one claimed.** `theorist_n176.py` picks the convention in which the (4, 1) family has Phi^4 [X] = -[X]. That is how K0 sees tau^4 X ~ X[1], so in this convention [tau X] = Phi[X] and [Y[r]] = (-1)^r [Y]. The mechanism tau^9 X ~ sigma(X)[2] then requires Phi^9 [X] = **+**[sigma X]. All 4 "hits" (3-3 <-> 6-6, 12-12 <-> 15-15) come with sign **-**, which the [2] shift rules out. So the necessary K0 condition fails for **14 of 14**, not 10 of 14. The text says "holds for 4 of 14 ... sign -", which is false as written. The refutation stands, and is stronger.
2. **Wording (small).** The lemma is stated for "f = x + 1", but the code takes K for the factor (x + 1)^3. The symmetry argument needs Phi = -1 on K. That holds here only because ker(Phi + 1) = ker(Phi + 1)^3. State this, or the lemma reads as covering Jordan blocks, where C|K is not symmetric.

Cases the author did not check, and what I found:
- **The other Coxeter convention.** Same kernels, same ternaries (checked).
- **Indefinite blocks.** Correctly marked "not compared".
- **The n = 12 group-of-140 pair.** The rank-2 (x + 1)^2 forms are literally equal, [[2,0],[0,3]], so nothing can be gained there. The text says "agree by theta series", which understates it: they are identical.

## New?

I grepped `research/` (EXPERIMENTS, FINDINGS, HYPOTHESES, RETRACTIONS, literature/) for eigenlattice, theta series, class number, spinor, Hensel, Z_p, "Phi = -1" and "eigenvalue -1". Nothing found. The only literature hit for these terms is a single .tex source in `literature/sources/`. It is not about this.

E-366 (3) records the plant as "still not exact" and calls its fine invariants (SNF plus q-histograms of the pieces) genus-level. E-291 names a class-number route but never ran it. The mechanism was guessed in round 143 (`rounds/143/skeptic.review.md`, item 5: "class-number phenomenon"); the submission cites this correctly. The concrete certificate and the local closure are **new**.

## Evidenced?

Yes, for (1) and (2):
- the ternaries are printed;
- the isometry M and the 2-adic c are printed;
- the counts are exact.

Anyone can check (2) by hand in a minute, without re-running anything.

The *Power* line holds:
- The local test says NO on the q_S plant (0 mod 3, which I reproduced) and YES on the disguise.
- The eigenlattice invariant is necessary for YES by the lemma, so it cannot give a false NO.
- It said EQUAL on the disguise, so the code does not split equivalent pairs.

One gap. On the plant, the invariant's only demonstrated power is the plant itself. That is fine for a one-pair claim. It is not enough for the "F-055's NO side gains an invariant" line in Next. How often the invariant fires is unknown until it is run over the 438 plants.

## Scope

The title and claim match what was checked: one pair, p = 2 and 3, and p = 19 explicitly not covered. Point (1)'s "no mod 4, mod 8, or 3^k check separates" follows from Z_2 and Z_3 solutions, so it is not over-reached.

Two wording corrections:
- **Side note:** "refuted at K0 for all 14 (the 4 order-2 matches have sign -, incompatible with [2])".
- **Next, chair bullet:** "F-055's NO side gains an exact certificate for this pair; the invariant's hit rate on other same-q_S NOs is unknown."

## Required for acceptance

1. Correct the N_17(6) side note: 14 of 14 fail the K0 condition under the convention the script selects. The 4 sign-minus matches are not partial support. Re-derive the "degree 9 with a sign twist" paragraph if it leaned on the 4.
2. Add one sentence: ker(Phi + 1) = ker(Phi + 1)^3 (rank 3) for both matrices, which is why C|K is symmetric. Restrict the lemma's symmetry clause to the actual eigenspace.
3. Next to the reproduction commands, note that `plant` and `qs` each take about 9 min when run together and about 3 min when run alone.
