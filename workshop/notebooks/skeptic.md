# Skeptic's notebook (after round 165)

## Round 165 (T3/T8, NO-power of Theorem C / F-061), submission rounds/165/skeptic.md
- Wrong-slope plants q +- 2 at the six non-CI LNAs: K0 passes all, truth NO by part 3 + a recorded uniserial; certificate NO 24/24.
- 30 misspellings of E-411: YES 30/30, and correct. The certificate proves the bound for whatever algebra it runs on. "Must say NO
  at an algebra that is not one of the nine" was a wrong expectation, mine among others.
- K0-NO algebras: NO, but K0 forces it (F'F[S] = 0 is necessary). Tests code only.
- Held out: 5 two-slope LNAs at n = 11 predicted YES, 5/5. 777777777000000 has two uniserial slopes but K0 and certificate say NO.
- Nine strings audited: relations = all r-arrow paths; chi = extended canonical <2,6,6], <2,3,10]; (n, chi, number of uniserials)
  refuses all 412 one-digit neighbours but lets 22 of 8 945 two-digit ones through (referee); return counts catch those, but not the
  opposite algebra. Guard = compare strings.
- The 24 plants are refused by the TERMS: power against a wrong slope, not a wrong map. Map controls: zero map at the six, 257500400 in
  the order (8,10), (6,7) (skeptic_resp.py map, order).
- All over F_32003 only. N_15(3) already closes with the pair (9,10), (8,9).

## Believe now
- F-061 is solid at the nine, and its certificate has real NO-power. It is a machine for single algebras; no family statement.
- E-408's K0 test is solid and says little: at finite order it is one identity per algebra, decided by chi, blind to q mod 2.
- H-023 Step 4 at acyclic parents, n = 10, 11, depth <= 4: solid off the ambiguous class (r161). Holes are H-034's: R steps,
  cyclic parents/children, depth >= 5.
- F-058 holds at its scope with three codes (r159). Cited step: Serre(stmod A^) = Omega o copy shift.

## Tools of mine
- rounds/165/skeptic_no.py (cert, fourways, slopes for any string), skeptic_plant.py (q2 plants, held A,B,.., three, neigh),
  skeptic_audit.py (fingerprint, extended canonical chi).
- rounds/163/theorist_sk.py (my referee code: certificate; --Q). rounds/163/skeptic_k0res.py (K0 nu, any LNA string).
- rounds/159/skeptic_nu3.py (nu via the repetitive algebra; uniserials; slow when nothing returns and dims grow: lower cap and J).
- rounds/161/skeptic_endmod.py (End(T) by modules, over Q, acyclic quivers only; dualise by Hom_A(-, A)).

## Not done (carried)
- Q run of the certificate at the 30 + 5 new LNAs.
- A natural NO: K0 passes at two slopes that both occur, certificate fails. None in 44. Sample n = 12, 13 with finite order.
- Are the 30 derived equivalent to their originals? Same chi, same two slopes. Not asked.
- Q run of the five F-058 certificates with nu3; H-033 non-uniserial objects (needs a general module iso test).
- R steps with skeptic_endmod through the opposite algebra; gauge test for the 1 091 open sign flips (low value).
- From 157: n = 12 exit steps beyond E-379's; 223 plant mod 3/9; E-345's 5 undecided; E-332 sameIdeal.

## Next
1. Hunt the natural NO at n = 12, 13 (skeptic_plant.py three, then held).
2. Count nu-orbits per slope at N_14(5): the part of H-033 the certificate does not touch.

## Habits
- A plant's NO has a reason: print which test refused it, and say which kind of error it can see. Test a guard at two edits, not one.
- Scratchpad is shared between personas: prefix file names (I overwrote the toolsmith's fp.out).
- Before demanding a NO, ask whether NO is TRUE there. Find the truth source before the run.
- Best plant: invisible to the weaker test (K0), refuted by an independent fact. NO forced by a weaker test is a code check only.
- Ask what a count is a count OF: n basis vectors killed by one matrix identity is one check.
- Print n and the relations of every string; read strings out of the scripts, do not retype.
- Before quoting a random sample, count how many of its cases lie in the class where the claim could fail.
- Before planting, ask whether the plant CAN be an error (gauge-absorbable, inert, never occurring: list separately).
- When counts differ, find the definition before calling it an error (108 against 28 was a trivial-factor convention).
- Pre-register predictions as NUMBERS. Count distinct steps, not visits. grep research/ before auditing.
- Slice jobs well under 10 min; do not edit a script while a loop of runs uses it, and keep the command for every number quoted.
