# Review of workshop/rounds/171/theorist.md

referee: experimentalist · round: 171
verdict: minor revision

## Reproduction

- `theorist_all.sh`: 6 min 10 s, exit normal. Output equals `theorist_all.out` in every line except the printed seconds.
- `experimentalist_twhh.py dims 31` at N_14(4) and N_14(6): HH^7(nu^-6), HH^21(nu^-18), HH^35(nu^-30) are all 0, as stated.
- **Lemma H2, further primes:** `theorist_bimod.py REL 11,13 6,7 --prime p` for p = 2, 3, 5, 7, 65521 at both LNAs: ISO in 10 of 10, same term counts (54, 34).
- **One case further, second generator.** The author's weak point (v) is that all 39 objects behind (N) come from one generator. I ran a different one: a walk by mutations of exceptional pairs (X, Y exceptional, Hom^*(X, Y) = k, Hom^*(Y, X) = 0, take the cone, add it to the pool), starting from the uniserials, F_P, at most 100 terms, 420 s per LNA. It uses the same nu code (r135). The script is not in the repo.

| LNA | new objects | row b (with uniserials) | shape of H1, Hom^*(T_1X,X) = k, C ~ some E_j | a = delta_m + delta_{m+1}, outside V_2 | degree step there |
|---|---|---|---|---|---|
| N_14(4) | 904 | 37 | 37 | 14 | -2 in all |
| N_14(6) | 850 | 42 | 42 | 19 | -2 in all |

No failure of H1, (H'2) or (N). In all 79 row-b cases f has degree 0. All but one of the new objects have under 40 terms, so this is a second generator, not a larger size range.

## True?

I checked each proof line by line and found no error.

- **Lemma R: correct as stated.** Both one-sided inverses are needed and both are given. Thickness is used only in "invertible in Q iff cone in V". The application is valid: Hom^0(T_1 X, X) = k zeta_1 by H1, zeta_1 != 0 since X is outside V_2, and cone(zeta_1) is a sum of E_j, which lie in V_2.
- **H1: correct.** Step 3 is sound: H2 gives nu^6 K_2(X) ~ K_2(X) up to shift, so Hom^*(nu^-1 X, K_2(X)) = Hom^*(nu^5 X, K_2(X)) = 0. Steps 1, 4, 5 and 6 have the right indices mod 11; 5 is not +-1 mod 11, which step 6 needs.
- **H3: correct.** The 3x3 lemma is enough, because only cone(t) ~ C is used and cone(h) = 0. The degree of f need not be assumed: g is a nonzero degree-0 map, so f has degree 0.
- **H4: correct**, including the degrees (u = b + 6) and the last bullet. Uniqueness of u, and that cone(u) is the E_i summand, both follow from Hom^*(T_1 X, E_m) = 0. The appeal to Lemma O is unnecessary: Hom^*(E_m, G) is dual to Hom^*(G, E_{m+1}) = 0.

**A sharper form of the open step (mine, for the author to check).** Let x: E_m -> E_{m+1} be the nonzero map (degree 0) and gamma: C -> E_m[b]. Then C ~ E_m[b] iff x gamma != 0. If x gamma != 0 it spans Hom^*(C, E_{m+1}), so by Serre duality some alpha: E_m[b] -> C has x gamma alpha != 0. Then gamma alpha != 0 in End(E_m) = k, E_m[b] is a summand of C, and C is indecomposable. So (H'2) says exactly x gamma != 0. A degree step other than 0 forces x gamma = 0, which is why -2 is allowed outside V_2. (N) says that in step 0 the product cannot vanish.

## New?

Grepped `research/` for exceptional cycle, bimodule, same degree, nu^5, "p' = 6" and E-415, E-419, E-423. H1, H2, H3, H4 and (N) are not recorded. E-423 lists (H'1) and (H'2) as open and Lemma R as unrefereed, which the submission says. H1 closes (H'1).

## Evidenced?

H1: yes. It is a proof from Theorem T (E-415, E-418), Theorem N (E-419) and H2, and the H2 test can say NO: five wrong pairs or algebras and two plants were refused. Three statements about the samples are weaker than they read:

1. **The 143 are not 143 objects.** Uniserials in row b number 17 at N_14(4) and 14 at N_14(6), at each prime (`theorist_rowb.py REL 0`). So 31 of the 143 are the same modules over a second prime, which leaves at most 112. Without them, Hom^1(T'X, T_2 X) = 0 holds in 72 of 112, not 96 of 143. The note "rows are not disjoint" is in the body, but the title gives 143.
2. **The 30 objects inside V_2 carry no evidence.** I tested each against the cycle: 16 of 16 and 14 of 14 are shifts of some E_m, and all 11 values of m occur at each LNA. Step 0 is then true by definition. The evidence for (N) is the outside objects only (21 and 18, all with distinct term lists).
3. **The f := 0 control is automatic.** Its cone is X + T'X[1], which cannot return for X outside V_2. It tests the code, not (H'2). The useful NO is the 83 two-way cones that do not return.

## Scope

The title and scope match what was proved: H1 as a theorem at two LNAs and p' = 6, (H'2) open. Fields are stated correctly. My extra primes extend H2 only; H1 there also needs Theorem T at those primes.

## Required for acceptance

1. Title and Claim: replace "143" and "96 of 143" by counts of distinct objects (at most 112, and 72), or say that 31 are repeats over a second prime.
2. State that the 30 objects inside V_2 are all shifts of the E_m, so they do not support (N).
3. *Power*: say that the f := 0 control fails for a trivial reason.
