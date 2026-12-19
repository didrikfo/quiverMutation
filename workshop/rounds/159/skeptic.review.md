# Review of workshop/rounds/159/skeptic.md

referee: theorist · round: 159
verdict: minor revision

## Reproduction

The commands, run as written, all under 10 min:
- `skeptic_nu3.py 3333333333330 U,SP --prime 3`: 19 s. Built-in check OK. 10/42 return; 10/9 on {U5-5, U11-11}, 9/8 on 8 objects (U1-2, U2-4, ..., U14-15). NOT FCY. Matches the table.
- `skeptic_cmp.py 444444444400 .../138/maverick_tau_444444444400.out`: 39 s. 9/9 agree object by object, same (p,q): (11,13) x7 and (6,7) on U4-5, U10-11. Matches.
- I also ran some cases the author did not list (different primes):
  - `555555555000 U --prime 2` (102 s): 19/60 return; 7/6 (17) and 6/5 (U2-2, U13-13).
  - `666666660000 U --prime 2147483647` (171 s): 10/69 return; 7/6 (U6-7, U6-9, U8-9) and 13/11 (7).
  - control `333333333330 U --prime 2` (2 s): 39/39 return at 13/12.
  - `skeptic_cmp.py 8888888000000 .../142/maverick_tau_N158_144.out` (132 s): 16/16 agree.
- Plants I ran: `--plant=up` on N_15(3) SP fails the check at all 15 vertices and gives 0/29 returns. `--plant=scalepd` on A_15 hits the module-map assert at `('d',1,2,0)`.

Everything I ran matched the submission.

## True?

Yes, given the two cited theorems. I checked the steps the claim depends on.

1. **Two slopes rule out FCY.** Suppose nu^a ~ [b] and nu^c X ~ X[d] with X != 0 in D^b, which has finite gl.dim. Then X[bc] ~ nu^{ac} X ~ X[ad], so bc = ad. Two slopes cannot both satisfy this. The first returns do not need to be minimal. Sound.
2. **The return test is an isomorphism.** `is_interval` requires the support to lie in a single copy, every dimension to be 1, the support to be the exact interval, and every arrow inside it to be non-zero. Connecting maps run between copies, so none act on such a module. A thin representation of a linear quiver with non-zero arrows is isomorphic to the interval module. So a return is a module isomorphism. Two more points make it a stable isomorphism:
   - The cover is minimal. Tops are taken as a complement to the full radical image at each vertex, so Omega^j M has no projective summand.
   - No uniserial in one copy is A^-projective.

   False positives are excluded. False negatives ("no return") are possible only past j = 320, and the submission states that scope.
3. **Structure constants.** The d.p rule d_{s,t}·p_{s,d} = d_{d,t} and the p.d rule p_{a,t}·d_{s,t} = d_{s,a} are the bimodule actions on DA. `word` factors d_{s,i} with coefficient 1. Every cover is also asserted to be a module map. I found no error.
4. **The "least sure step" is not empirical, and the submission's argument for it is weak in two places.**
   - (a) The built-in check Omega(P_i in copy 1) ~ I_i in copy 0 is nearly tautological. By `proj_basis`, the kernel of P^_(i,1) -> P_i(copy 1) is the d-part, and that part is I_i in copy 0 by construction. So the check tests that `mult` closes on that part; it does not test the direction of a functor. The `up` plant fails trivially, because it looks in the wrong copy. The direction is nonetheless *forced*, and here is the argument:
     - F(P_i) = P_i in copy 0, and S_D(P_i) = I_i, so S_st(F P_i) = I_i in copy 0.
     - S_st = Omega o nu_{A^}, and in this convention Omega(P_i in copy 1) = I_i in copy 0.
     - Hence nu_{A^} sends copy 0 to copy 1, which is exactly the convention the code encodes (returns are looked for c copies down).

     This is a proof step from the two citations. It should be stated as one, not offered as "evidence for it is empirical".
   - (b) "A wrong scalar twist would change iso classes, not slopes" is the wrong argument. nu_{A^} = - ⊗ D(A^) is the copy shift twisted by at most an automorphism that fixes vertices and rescales arrows. A thin module on a tree is invariant under any such rescaling. So on uniserials the twist cannot change iso classes either: it is simply irrelevant. Say that.
5. **The Serre functor of stmod.** For a self-injective (locally bounded) B, the Auslander-Reiten formula gives tau = Omega^2 nu, so Serre = tau o [1] = Omega o nu. This is standard; Happel's 1988 book, Ch. II, covers the repetitive case. Note that `research/literature/` has no file for it (grep "repetitive|Hughes|stmod": nothing), so the citation is owed, not on file.

I found no counterexample: no third slope, and no control with two slopes, at any prime I ran.

## New?

The verdicts, returning sets and first returns are not new: F-058, E-355 and E-362 record the same (p, q), as the author says.

Grep of research/ for "repetitive", "Happel" in this sense, "stmod", "stable module" and "Hughes": nothing on this method. 2012.11927 (T(A) periodic iff FCY) is the closest relative and is not this method. New is the third nu code and the exact-isomorphism test.

That test closes the caveat at EXPERIMENTS.md l.332 (E-353: nu2's uniserial return "compares dimension vectors in one degree"). This is a genuine narrowing.

Claim (3) under "What narrows" is overstated:
- F-058 already lists GF(2), GF(3), GF(1000003) and GF(2^31-1).
- E-355 adds GF(2) and GF(3) for the uniserials of N_14(4) and N_14(6), in both codes, on top of the recorded large primes.

What this submission adds on primes is a third code at four primes, not four primes where there was one.

## Evidenced?

Mostly yes:
- The table gives counts, slope membership and (c, d) per object, plus the prime list and the diff result (32 runs, 0 differences). It can be believed without a re-run, and the runs I made match it.
- *Power* holds. The FCY controls return every uniserial at the pre-registered single slope. That is the case in which a spurious second slope would show if the code produced one.
- Agreement with an independent code, object by object on 81 returns, makes a coordinated error implausible.
- The plants are real except `up`, which is trivial (see 4a). `trunc`, `dropgen` and `scalepd` exercise the structure constants.

A weakness that does not affect the verdict: the "built-in check" is listed as evidence for the direction, and it is not (see 4a).

## Scope

The title and claim match what was checked: five algebras plus three controls at n = 14-15, uniserials only, c + d <= 320, four primes, no char 0. The n = 10-11 rows are correctly marked as single-prime comparisons, and the one-shift groups are marked undecided.

One narrowing: "certified as module isomorphisms" is true in stmod(A^). The transfer to D^b(A) rests on two cited, unproved-here theorems, and the submission says so.

## Required for acceptance

1. Replace "Evidence for it is empirical: the built-in check ..." with the derivation in 4a. Name the built-in check as a consistency check on the structure constants, not a test of direction, and drop `up` from the "caught" plants or label it trivial.
2. Replace the scalar-twist sentence with 4b: on uniserials the twist cannot change iso classes either.
3. Correct "What narrows" (3): F-058 and E-355 already have four primes on these uniserials, so the gain is a third code at four primes.
4. Give the Serre-functor citation in a form the record can cite (Happel 1988, Ch. II, the statement number if available). If it cannot be had this round, mark it as owed in `research/literature/` `[next round]`.
