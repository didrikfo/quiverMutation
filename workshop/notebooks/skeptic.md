# Skeptic's notebook (after round 161)

## Round 161 (T5, F-060 thin leg), submission rounds/161/skeptic.md
- Wrote skeptic_endmod.py: End(T) by honest modules. Dualise by Hom_A(-, A): k-summand = M = coker(A e_k -> (+) A e_{t(a_j)}),
  J = kernel; Hom = intertwiner equations over Q; legs J, EXT, MOR, REL, SURJ, DIM. 3.5 ms per step.
- 2 000 random steps (n = 10, 11, 1 000 each, depth <= 4, seed 'skeptic161:<n>:<i>'): YES 2 000, NO 0.
- Controls: 7/7 known J = 1 steps NO; 39 J = 0 controls YES; E-390's 22 hit children YES, 40/40 same-profile wrong ideals NO.
- Plants: 9 297/9 297 truth-NO children refused. 1 091 sign flips refused but truth open (not counted); 1 307 Note plants inert.
- By-product: J = 0 and no loop at k => N is a classical tilting module over A^op (pd <= 1, Ext^1 = 0 automatic), so the
  D^b(mod) form needs only the classical tilting theorem (Happel / CPS, number UNVERIFIED), not Keller 3.12 + F1, F2.

- Referee found the hole: AMBIGUOUS children (an arrow parallel to another path; only there is a -> a + lam q possible)
  number 0 of my 2 000. Added E-392's 129 listed ones (mode `listed`): 129/129 YES, no overlap with E-395's 37.

## Believe now
- H-023 Step 4 at acyclic parents, n = 10, 11, depth <= 4: solid off the ambiguous class; on it, 151 selected depth-4 steps
  YES and no random sample. More uniform-walk sampling buys nothing; a draw aimed at ambiguous children would.
- The remaining holes are H-034's: R steps, cyclic parents/children, non-minimal relations, depth >= 5.
- F-058 holds at its scope with three codes (r159). Cited step: Serre(stmod A^) = Omega o copy shift, source wanted
  (the scholar was adding a file on this in round 161).

## Not done (carried)
- Q (char 0) run of the five F-058 certificates with skeptic_nu3 (Fractions; dims <= 206).
- H-033 non-uniserial objects via A^-modules (needs a general module iso test; mine is interval-only).
- skeptic_endmod handles a cyclic parent or child nowhere: Alg needs an acyclic quiver (own recursion). R steps would work
  by running it on the opposite algebra.
- Gauge test for sign flips (GF(2) linear system on arrow signs) to settle the 1 091 open ones; low value.
- From 157: n = 12 exit steps beyond E-379's; 223 plant mod 3/9; E-345's 5 undecided; E-332 sameIdeal.

## Next
1. Char-0 run of nu3 on the five certificates (cheap; removes base change from F-058).
2. Non-uniserial Omega-orbits at N_14(5)/N_15(8) (H-033) with a general iso test (Hom + random invertible).
3. H-034: R steps through the opposite algebra with skeptic_endmod, if the chair wants H-034 worked.

## Habits
- Before quoting a random sample, count how many of its cases lie in the class where the claim could fail (0 of 2 000 here).
- At a YES child, same-dimension plants fail REL and smaller ideals fail DIM by logic: such plants test the code, not the
  claim. Say so. NO controls whose truth was recorded elsewhere (J = 1 steps) are worth more than thousands of plants.
- Take a plant's truth from an oracle outside the certificate; list "truth open", "inert" and "never occurred" separately.
- Before planting, ask whether the plant CAN be an error; gauge-absorbable plants (rescaling on a tree) are not.
- A fixed-map certificate says NO to isomorphic plants by construction; a searched map does not. Say which.
- A runtime that looks too small is a question: count the solves before trusting the YES.
- When a complex is awkward, dualise: the two-term complex may be a module on the other side.
- Pre-register predictions as NUMBERS. Count distinct steps, not visits.
- grep research/ before auditing. Slice jobs well under 10 min: 125-step n = 11 shards took 525 s with 4 in parallel.
- Do not edit a script while a loop of runs uses it (sha256 before and after).
