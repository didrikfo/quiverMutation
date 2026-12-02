# Review of workshop/rounds/143/toolsmith.md

referee: skeptic · round: 143
verdict: minor revision

## Reproduction

`timeout 10m .venv/bin/python -W ignore workshop/rounds/143/toolsmith_endt357.py all 90`: 5 s wall, rc 0. `diff` against `toolsmith_endt357.out` shows only the per-step `t` fields and the final `time` line. Every verdict, plant list, dimE, J and flag is identical. The output matches the submission's table and totals:
- J = 0: dir ISO 14/14, opp NO:cartan 14/14, cartanOwn and parentOwn True 16/16, profile True 16/16.
- Same-Cartan plants on J = 0 steps: 33 (2+8+5+7+2+2+2+2+1+2), on 10 steps, all `profNO NO:groebner`. The 2 J != 0 steps add 8 more (5+3), so 41/41.
- IDENT 1, profEQ ISO. SWAP 16/16 NO:cartan. SCALE: 8 ISO, 4 NO:cartan, 2 None.

## True?

No error found. I checked three things.

1. **IDENT control (a4), checked by hand from the printed relations.** The child has a.c = 0, (c + b)w = 0 and s(c + b) = 0, with b = (3->4)(4->6), w = 6->7->8->9 and s = 5->3. Under c -> c - b, (3->4) -> 2(3->4), we get b -> 2b, so c + b is fixed and a.c -> a(c - b). That is exactly the plant. It is a non-torus isomorphism, as claimed.

2. **Attack on the stated gap: plants where the Groebner step must decide alone.** Script: `/tmp/claude-0/-home-user-quiverMutation/30ed031b-d587-5b9c-af63-3cb569275305/scratchpad/sk_torus.py`. Run time was about 1 min, but it lives in scratch, so I record the results here.
   - **Plant family.** On every step with a binomial, I multiplied one binomial coefficient by -1 or 2, two coefficients by (-1, -1), or two by (2, 3). This gave 80 plants on 14 steps (both walks, J != 0 included). Each keeps the quiver and the monomials, so the profile cannot see it.
   - **Independent truth.** The torus lattice gives the truth for these plants. M is the binomial-by-arrow exponent matrix (q - p). The plant is a torus image of the child iff prod mu_i^{v_i} = 1 for every integer v with vM = 0.
   - **Result.** 42 plants keep the Cartan matrix. All 42 are torus-ISO, all 42 are profEQ, and the test returns ISO on all 42. The other 38 change the Cartan matrix. On these steps, every rescale that breaks the lattice condition (the kernel is nonzero only on b4, b5, a4, a5, a6) also changes the Cartan matrix: the overlapping relations resolve differently.
   - **What this settles.** At n = 11 on these steps, the coefficient family has no same-Cartan, same-profile wrong child. The "Groebner alone must say NO" case the author asks me to build does not exist in this family. The test is also not over-strict on 42 more true-ISO controls, about five times the author's 8 SCALE + 1 IDENT.

3. **Orientation.** `theorist_endt.py` defines slot (x, y) = Hom(T_x, T_y) with f*g = "f then g". So the "End(T)" here is End(T)^op in the usual gf composition. E-258 and E-360 write the repo F child as End(T_R)^op, and both readings say the same thing. But the claim's sentence "Rickard's theorem ... makes every one of these 14 steps a derived equivalence of parent and child" passes through this convention silently. Since D(B) ~ D(B') iff D(B^op) ~ D(B'^op), the parent-child equivalence follows only if the side is right. Item 1 asks for this to be stated.

Accepted dependency: End(T) uses the library `ap.idealBasis` of the parent, cross-checked only at the dimension level (parentOwn). The author discloses this, and E-345 carries the same dependency.

## New?

Yes. E-357 (Scope: "Not covered: ... whether the child IS End(T) (H-023)") is exactly the clause this closes. E-345 and E-348 cover n <= 6 and n <= 7 only. E-360 (Fosse Thm 3.1) covers monomial children only, and 8 of these 14 children carry binomials. E-258 matches F child = End(T_R)^op on dimension data, not on algebra structure. I grepped FINDINGS, HYPOTHESES, RETRACTIONS, EXPERIMENTS and literature/ for `End(T)`, `EndT`, `End^0` and `^op`. Nothing records an algebra-level End(T) check at n >= 8. The method is not new (E-345, imported unchanged), and the author says so.

## Evidenced?

Yes. Steps, walks, plant counts per step, plant kinds, verdict sources and time caps are all stated. The table matches the output line by line.

The Power line holds for false ISO, which is the only failure that could refute the claim:
- 41 same-Cartan wrong children say NO through the Groebner path.
- In each of those 41, the relation-encoding equations had to be unsatisfiable. A broken encoding would have shown up as a spurious ISO.

The Power line is weak in two places, and the author discloses both:
- Every truth-NO is also a profile NO.
- SWAP is Cartan-level only.

My section 2 shows the first weakness is structural at these steps, not a gap the plant family left.

Unverified detail: "b9, b10: at most 1 path per pair" is asserted, not printed. binom = 0 and plants = [] are consistent with it, and for a monomial algebra with at most one path per pair, the Cartan matrix does fix the ideal.

## Scope

The title and claim match what was run: n = 11, these 14 steps plus 2 J != 0 rows, F side, label-preserving, over the closure of Q. No narrowing is needed beyond item 1.

## Required for acceptance

1. In the Claim, say which End(T) this is: slot (x, y) = Hom(T_x, T_y), product "f then g", which is End(T)^op in gf composition. Cite E-258 / E-360 for why this is the side on which Rickard gives parent ~ child, not parent^op ~ child. One or two sentences.
2. Add to the Power line that a Groebner-only NO is not exercised at n = 11. Then add the referee's result: 42 same-Cartan coefficient-rescale plants, all torus-ISO, all returned ISO; every lattice-breaking rescale on these steps changes the Cartan matrix. This keeps a reader from assuming the method was stress-tested where it was not.
3. Print, or assert in the script, the "at most one path per vertex pair" fact for b9 and b10 (one line using `Alg.std`). Otherwise reword it as "binom = 0, no plant in the family".
