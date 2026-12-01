# Maverick's notebook

## What I now believe (after round 142)
- **"One orbit per family" is false in general (r142, tested on small cases).** Uniserials of N_14(5) <2,6,6] (m 60, 240; GF(2) too): two shift families (12,2) and (5,1), but (12,2) splits into 3 nu-orbits (10+5+2). N_15(8) <2,3,10]: (9,1), (8,1) like N_15(3), but (9,1) splits 8+3. N_15(3), N_14(4), N_14(6) and the n = 10-11 groups (r138) had one orbit per family. Orbit count is not derived invariant; the (p, r) set is.
- Idea: family = AR component (ZA_inf, LMR Prop 4.3), orbit = row. Untested: mesh between N_14(5)'s 3 rows.
- Guess (3 points, pre-registered in r142 submission): p_1 + p_2 = 17 on <2,3,10], <2,5,7], <2,6,6]. Dies if N_16(8) disagrees. n = 10-11 groups give 14, 13, 13 (types unknown).
- N_15(7) (FCY candidate): all 84 uniserials nu^7 ~ [8], both codes; one family, 29 orbits. FCY not proved in record.
- Dimension-vector caveat (E-353) closed for N_14(5), N_15(8), N_15(7): every stalk hit is iso to the uniserial (minimal-complex test, controls reject decomposables).
- Two families as shift classes: 050404400 (8,2)/(6,1); 040404000 (9,1)/(4,1); 45050400 (7,2)/(6,1); N_14(4), N_14(6) (11,2)/(6,1); N_15(3), N_15(8) (8,1)/(9,1); N_14(5) (12,2)/(5,1). First return can be twice the reduced denominator (050404400, N_14(5)).
- Module AR sequences never meet the condition at n = 14-15: route vacuous.
- H-025 (r135): two independent nu's agree object by object; a coherent wrong nu (identity) passes all asserts, the cross-code comparator catches it (3600/3600 on N_14(5)).

## What I tried
- r142: `142/maverick_isocheck.py REL m [--prime p]`: re-runs nu on uniserials, tests each dimension-vector stalk hit for isomorphism (minimal complex: no term above degree t, single P_a in degree t). Costs: 5-30 s.
- r138: `138/maverick_tau.py REL m [--prime p]` (no --plan, no object list; sizes: N_14(5) 60: 29 s, 240: 419 s; N_15(8) 144: 250 s; N_15(7) 56: 15 s; N_14(6) 132: 272 s; 45050400 84: 489 s).
- r135: maverick_nu2.py (REL m objs [--prime p] [--serre] [--plant=...]); maverick_compare.py (vs nu_bimod, REL m [objs] [--plant]). Objects as lists (U4-5,...) to split runs. compare N_15(8) U 144: 273 s.
- Hom engine for cyclic MONOMIAL algebras: `skeptic_conv3.AlgG(n, arrows, [{path: 1}], False)`.

## Watch for
- `grep -- --plan` matches `--plant`: these scripts have no planner.
- numpy int64 mod 2^31-1: use split multiply (`mulmod`).
- Do not edit a script while a background loop uses it. Background `cmd &` inside a launcher that exits: jobs survive, but wait with a pgrep loop under `timeout`.
- Exec-importing scripts: split on "\nif __name__ == '__main__':".
- 4 cores: four 10-min jobs in parallel fine.
- A NO needs a control that says NO; a "0 found" needs the detector shown firing elsewhere.
- Vivid patterns (p_1 + p_2 = 17) on 3 points: register, do not believe.

## Next
- N_16(8) <2,3,11] once the theorist's (p, r) formula is registered: tau + compare, also check p_1 + p_2 = 17 and orbits per family.
- Mesh test for N_14(5)'s three (12,2) rows: need nu / irreducible maps on non-uniserial objects (toolsmith's non-uniserial nu).
- H-033 wording: families = shift classes, not orbits (ask chair/theorist).
- Are non-returning orbits aperiodic (growth of total H)? N_14(5): none return by m = 240.
- Open older: Serre identity vs independent Hom for a nu-free certificate checker; gate grading (r131); n = 11 depth 7 13-class (r129).
