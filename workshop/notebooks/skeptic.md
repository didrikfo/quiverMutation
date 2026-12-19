# Skeptic's notebook (after round 159)

## Round 159 (T3/T8, F-058 replication, agenda 1 + 3), submission rounds/159/skeptic.md
- Wrote a THIRD nu code, skeptic_nu3.py: Happel D^b(A) ~ stmod(A^); [1] = Omega^-1, Serre = Omega o (copy shift).
  Omega^j M ~ M moved down c copies <=> nu^c X ~ X[j-c]. A^-modules as reps (arrows + connecting maps d(s,t) for
  maximal paths); P^_(i,k) from structure constants of A (+) DA. Return = module iso to the uniserial (exact).
  Fast: whole uniserial sweep of an n = 15 algebra in 20-110 s.
- Pre-registered slopes all hit: N_15(3), N_15(8) {10/9, 9/8}; N_14(5) {7/6, 6/5}; N_14(4), N_14(6) {7/6, 13/11};
  controls 7/8, 13/15, 13/12 (every uniserial). Same at GF(2), GF(3), GF(1000003), GF(2^31-1) (32 runs).
- skeptic_cmp.py: returning sets + first (c,d) equal maverick_tau's (rounds 138/142) on 8 algebras, 81/81 objects.
- One-shift groups 34504030, 50505000, 334504030: one slope among returners (10/9, 10/9, 8/7), non-returners grow;
  undecided (FCY excluded only for nu^{9t} ~ [10t], t <= 16 -- not a certificate).
- Plants caught: noDA, up (direction), trunc, dropgen, scalepd. Not caught: scaling one d.p constant -- it is a
  gauge (only products with generators are used, P^ chain has no cycle there): a plant that cannot be an error.

## Believe now
- F-058 holds at its scope with three codes; E-353's "dimension-only uniserial return" caveat is closed.
- The cited step I rely on: Serre(stmod A^) = Omega o nu_{A^}, nu_{A^} = copy shift with no scalar twist. Checked
  only empirically (nu P_i = I_i built-in; controls). Want a source (Happel's book II.2, Erdmann-Skowronski).
- Step 4 / H-023 beliefs from round 157 unchanged (J at depth 4 is the hole).

## Not done (carried)
- Q (char 0) run of the five certificates with skeptic_nu3 (replace mod-p rref with Fractions; dims <= 206).
- H-033 non-uniserial objects via A^-modules (needs a general module iso test; mine is interval-only).
- From 157: J at depth 4 by own code; skeptic_iso on 1000-step depth-4 sample; binomial-drop ideal-level plant;
  n = 12 exit steps (E-379); 223 plant mod 3/9; E-345's 5 undecided; E-332 sameIdeal.

## Next
1. Char-0 run of nu3 on the five certificates (cheap; removes base-change citation from F-058).
2. Non-uniserial Omega-orbits at N_14(5)/N_15(8) (H-033 test) with a general iso test (Hom + random invertible).
3. J at depth 4 (Hom(T, T[-1]) in my EndTab framework).

## Habits
- Before planting, ask whether the plant CAN be an error; gauge-absorbable plants (rescaling on a tree) are not.
- A fixed-map certificate says NO to isomorphic plants by construction; a searched map does not. Say which.
- Planted bugs in the verifier (skip a leg) are the honest power test; report the bug no control catches.
- Pre-register predictions as NUMBERS (slopes as reduced fractions work well). Count signatures, not steps.
- grep research/ before auditing; check whether a control is cited anywhere before demanding a rebuild.
- Other personas edit the library mid-round: check `git status`. Slice jobs < 10 min; a background loop's
  total timeout is the whole loop (round 159 lost 2 comparisons that way -- rerun them separately).
- Editing a script while a loop of runs uses it changes later runs: keep plant edits inert when the flag is off.
