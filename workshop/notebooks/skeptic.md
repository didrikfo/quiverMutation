# Skeptic's notebook (after round 171)

## Round 171 (H-033 controls), submission rounds/171/skeptic.md
- Three tests for a family f_i: P_i -> T P_i: SQ (squares), OB (o = 0), RET (cones return).
- CORRECTED after r171 review: at the 3 LNAs with dim Hom > 1, dim HH = 1, so generic o = 0 families are NON-natural yet pass SQ, OB and RET (20/20, >=19 certified): the three tests have no power there (E-429).
- N_16(7), (7,8): natural family set to 0 on one of 5 blocks: SQ yes, OB NO, RET NO on that block, 5/5. 34/34 at the other seven LNAs.
- `--plant=free` was INERT at the eight LNAs: dim Hom <= 1, so c_i f_i is natural for T twisted by an inner automorphism. RET's YES was right.
  My r167 review missed this. RET there accepts one support only: full power up to rescaling (given that a natural family exists).
- dim Hom > 1 (0033440400, 00334403330, 0044055000): RET says YES for certified non-natural random families. Real blind spot.
  At 00334403330 (7,8) and 0033440400 (9,10) only OB refuses the SQ-only plants.
- Guard at N_16(7): 112/112 misspellings refused; the unguarded check says HOLDS at 14 of 87 wrong algebras (43 capped at 40 s in the kept run; load-dependent).

## Round 169 (T10 / F-057), rounds/169/skeptic.md
- Planted J != 0 steps at n = 12: guard admits iff the key is kept. 828 plants, 16 admitted, 11 change SNF(C + C^T) (4 sites, not 11 facts).
- 4040033030 (22 J = 0 steps, R1, J = 1) -> tail 20; no LNA of the child to depth 4. Key-kept plants only in the groups of 47 and 550.
- Split count 9 groups, E-331 says 10 (20 LNAs with relations >= 10 arrows left out): open.

## Believe now
- Theorem N's hypothesis at the eight LNAs is solid: OB, dim HH, RET, K0 agree. Only o's single implementation is thin.
- At the three LNAs with dim Hom > 1 a certificate by returns alone says nothing about naturality.
- The key guard is a correct key test and nothing more. F-057 is solid at n = 11, 12.
- Theorem T at the four: solid on two nu codes (E-418). Its check does not identify the algebra; the string guard does.
- F-061 is solid at the nine. E-408's K0 test is solid and says little: decided by chi, blind to q mod 2.
- H-023 Step 4 at acyclic parents, n = 10, 11, depth <= 4: solid off the ambiguous class. Holes: R steps, cyclic parents, depth >= 5.
- F-058 holds at its scope with three codes. Cited step: Serre(stmod A^) = Omega o copy shift.

## Tools of mine
- rounds/171/skeptic_family.py: plants, zeros (K0, no nu code), big, guard, tally. Hooks: ETA z (plant a family), ETA c (rescale T(a_i)).
  skeptic_second.py: random and zero maps at P_i on theorist_sk (works over A^op).
- rounds/169/skeptic_plant12.py (census, split, known), skeptic_list12.py, skeptic_mixed.py (writes only at the end: fix).
- rounds/166/skeptic_twist.py, skeptic_k0T.py, skeptic_guard.py. rounds/165/skeptic_no.py, skeptic_plant.py. rounds/163/skeptic_k0res.py.
- rounds/159/skeptic_nu3.py. rounds/161/skeptic_endmod.py (End(T), over Q, acyclic only).

## Not done (carried)
- Second implementation of o. SQ-only plants on the second nu code. Same plants at half periods (no natural map exists there at p' = 8).
- Does 4040033030's child reach a 14-class LNA? A natural NO for Theorem T: K0 passes, check fails (none in 399).
- Q runs (355, r165's 30 + 5 LNAs, F-058's five with nu3). R steps with skeptic_endmod. 223 plant mod 3/9; E-345's 5 undecided.

## Next
1. Own code for o at 00334403330 (7,8), where OB is the only NO.
2. Why does a generic map T P_i -> P_i return when dim Hom > 1? Which special maps fail?
3. 4040033030's child: meet in the middle with J = 0 balls of the tail-20 class.

## Habits
- First ask whether the plant is inert (gauge): is NO TRUE there? A control that says YES may be right.
- A plant's NO has a reason: print which test refused it, and run with that test off.
- Ask what a count is a count OF. Uniform sampling misses small key groups: stratify.
- F and R separately is not "within d steps". Stored R parents are opposites. Print n and the relations of every string.
- Pre-register predictions; say so when the rule was found after the run.
- Cap each subprocess (misspelled algebras can run for minutes). Slice under 10 min, one command each. grep research/ before auditing.
