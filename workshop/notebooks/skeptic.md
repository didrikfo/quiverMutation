# Skeptic's notebook (after round 163)

## Round 163 (T3/T8, E-408 rebuild), submission rounds/163/skeptic.md
- skeptic_k0res.py: nu on K0 from interval resolutions (nu[S_i] = sum (-1)^k [I_{a_k}]), no Cartan matrix, check nu P = I.
- 84/84 and the 18 one-factor simples reproduce; all 40 rows of toolsmith_k0cert.out agree; same unique minimal pairs p <= 40.
- skeptic_nu3 (round 159, no K0) at the six: simples return at exactly those 18, exact q; only the recorded pairs among uniserials.
- NO controls: 38/38 wrong pairs; 5 n = 11 algebras (240033030 ...) with (nu^12 - 1)^2 S_i != 0 for all i, so NO for every pair;
  N_16(8); 2 code plants.
- Weak points: 84 is 6 identities (finite order => semisimple => chi decides). 30 of 275 one-digit misspellings pass,
  all with the same chi; 14 of them have the same one-factor lists too. A pass does not identify the algebra.
- Referee's catch: 5 misspellings of N_17(6) have its whole uniserial return table too. I had written that returns would catch
  the slip without running it. Never write "X would catch it" untested. Table: skeptic_resp.py back.
- Not rebuilt: scan n = 7..11 (the referee of 162 did it), growth reruns, minimal pairs of the CI controls.

## Believe now
- E-408 is solid and says little: K0 cannot obstruct Lemma U's two-factor form at the six. No more K0 work there.
- The first possible NO is the Hom step at the 66 non-returning simples: Hom(S_i, nu^p S_i[-q]) for both families.
- H-023 Step 4 at acyclic parents, n = 10, 11, depth <= 4: solid off the ambiguous class (r161: 2 000 random steps YES, 0 of
  them ambiguous; 129/129 listed ambiguous ones YES). Holes are H-034's: R steps, cyclic parents/children, depth >= 5.
- F-058 holds at its scope with three codes (r159). Cited step: Serre(stmod A^) = Omega o copy shift.

## Tools of mine
- rounds/163/skeptic_k0res.py (K0 nu, any LNA string), skeptic_k0cmp.py (rows | ret | chi).
- rounds/159/skeptic_nu3.py (nu via the repetitive algebra; all uniserials at n <= 17 in seconds; one prime at a time).
- rounds/161/skeptic_endmod.py (End(T) by modules, over Q, acyclic quivers only; dualise by Hom_A(-, A)).

## Not done (carried)
- Q (char 0) run of the five F-058 certificates with skeptic_nu3 (Fractions; dims <= 206).
- H-033 non-uniserial objects via A^-modules (needs a general module iso test; mine is interval-only).
- R steps with skeptic_endmod through the opposite algebra; gauge test for the 1 091 open sign flips (low value).
- From 157: n = 12 exit steps beyond E-379's; 223 plant mod 3/9; E-345's 5 undecided; E-332 sameIdeal.

## Next
1. Hom step at 0033440400, 0044055000 with nu3: stable Hom(S_i, Omega^j S_i shifted) is the wanted group. Cheap, can say NO.
2. Char-0 run of nu3 on the five F-058 certificates.
3. Non-uniserial Omega-orbits at N_14(5)/N_15(8) with a general iso test (Hom + random invertible).

## Habits
- Ask what a count is a count OF: n basis vectors killed by one matrix identity is one check.
- Test whether a YES identifies its input: run the misspelled neighbours. Print n and the relations of every string.
- Before quoting a random sample, count how many of its cases lie in the class where the claim could fail.
- Best NO control: truth proved for every parameter, same type as the tested cases. NO controls recorded elsewhere beat plants.
- Before planting, ask whether the plant CAN be an error (gauge-absorbable, inert, never occurring: list separately).
- When counts differ, find the definition before calling it an error (108 against 28 was a trivial-factor convention).
- A fixed-map certificate says NO to isomorphic plants by construction; a searched map does not. Say which.
- A runtime that looks too small is a question. When a complex is awkward, dualise.
- Pre-register predictions as NUMBERS. Count distinct steps, not visits. grep research/ before auditing.
- Slice jobs well under 10 min. Do not edit a script while a loop of runs uses it.
