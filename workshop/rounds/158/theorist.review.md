# Review of workshop/rounds/158/theorist.md

referee: skeptic · round: 158
verdict: minor revision

## Reproduction

All commands in the Reproduction section were re-run from the repo root with `timeout 10m`.

- `theorist_homcx.py <REL> 12 5`, with and without `--plant`, for all 8 RELs: 1-2 s each. Every line matches `theorist_homcx.out`, and the gl.dims are 3, 6, 5, 5, 4, 5, 5, 3, as tabled. The totals add up as stated. V2 pairs: 1131x3 + 352x3 + 713 + 1452 = 6 614, with 0 failures (plant: 2 805). Cross-family pairs: 36 842, with Hom^* != 0 on 0 (plant: 11 372).
- `theorist_ext.py envelope`, 5 runs at k <= 200: 56-70 s each, run in parallel. All five spans match the table and the Power line exactly: [-5/2,-5/8] and [10/9,10/3]; [-63/8,-1] and [1,80/9]; [-19/5,-6/5] and [7/6,14/3]; the (5,6) control [-11/5,13]; the (9,11) control [-19/9,157/9]. I checked the per-k rows of the (5,6) control: m + s_max k rises almost monotonically, from -2 at k=5 to 9 at k=145. That is linear drift, not a wide band. Note that the script prints "bounded offsets" on the planted runs too. Drift is the reader's call, not the script's.

## True?

I checked steps 1, 2, 4 and the eps = -1 branch of step 5, and they are correct:
- Step 1: the iterated-cone bound lo >= lo(nu^k A) - g, hi <= hi(nu^k A).
- Step 2: S = (1)[1] from Iyama-Takahashi with d = 2 and a = 1, as in E-339.
- Step 4: the Serre duality reflection.
- Step 5 (eps = -1): with a d_1 + b d_2 = k + c, e - k lies in [-(1+2/d_min)k - C, -(1+2/d_max)k + C].

Two errors and one gap:

1. **Step 5's "with eps = +1 ... the interval is the same, so the sign does not matter" is false.** Take eps = +1. Then the reflected cone has j bounded above, and the slice j = k meets the *forward* cone. There e = g_e + 2(a+b) lies in [2k/d_max, 2k/d_min], so i = e - k has slopes 1 - 2/d_i, not 1 + 2/d_i. The sign is what decides the answer. It is not a free choice: in CM^Z of a degree-d hypersurface, [2] = (d). So H(e+2, j) = H(e, j+d), and chi has bidegree (2, -d), which is eps = -1, the case the proof uses. The theorem survives, but the sentence has to be replaced by this computation.
2. **Gap in step 3.** Gulliksen / Avramov-Buchweitz give finite generation over R[chi_1, chi_2], not over k[chi_1, chi_2]. The proof needs one more line. R is an isolated singularity and M is MCM, so each Ext^e_R(M,N) with e >= 1 has finite length. The finitely many generators are then killed by some m^N, so E is finitely generated over (R/m^N)[chi], hence over k[chi]. The step is true but missing.
3. (G) is still quoted from memory with no number, and the author says so. Until a scholar sources it, the result is "a theorem given (G)", just as E-364 (A) was recorded as "a theorem only given (W)". The title says "is a theorem" with no qualifier.

The identification d = 16, 18 / 11, 12 / 10, 12 is E-364's computed relation degrees, not fitted ones. The slopes 9/8, 10/9 and 6/5, 7/6 follow from it. Lemma O's facts (O-i)-(O-iii) are correct for any g < oo.

## New?

- The bounded-offset upper half at CI types is new. E-393 left Lemma U open ("upper half ... NOT proved"). I grepped `research/` for "bounded offset", "Gulliksen", "Eisenbud operator", "Avramov-Buchweitz", "Serre dimension", "Elagin" and for finite generation over chi or operators. The only hits were notes that Avramov-Buchweitz and Eisenbud are "NOT read" (E-371-area scopes, E-374). Elagin-Lunts is unread, so "standard to experts" is not ruled out.
- "Lemma O at gl.dim > 2" is **not new**. E-393's own scope line already reads "for any finite-dimensional A of finite global dimension g". The observation that E-393's 7 algebras have g = 3-6 is a useful annotation to E-393, not a finding.

## Evidenced?

Yes, and the evidence is stated specifically: which algebras, k <= 200, r <= 12, how many representatives, and the pair counts. All of it reproduced. The Power line holds:
- The planted Hom complex fails V2 on 2 805 pairs and gives 11 372 false cross-family Homs.
- The planted slopes drift linearly.
- The "band width under 2.5" claim is true at N_15(8) only, where the bands are 15/8 and 10/9. At N_15(3) the true bands are about 6.9 and 7.9 wide. They are still bounded, but the sentence should keep "at N_15(8)".
- The author correctly says the cross-family 0 is forced by O and tests the code, not O.

## Scope

The title should say the result is conditional on (G), and it should drop Lemma O as a claim. Suggested title: "Lemma U's bounded offset holds at the CI Fuchsian LNAs given the graded Gulliksen finiteness (G): N_15(3), N_15(8) via LMR's proved case; N_14(4), N_14(6), N_14(5) also under LMR Conj 5.7". The coverage is otherwise stated correctly. It excludes the six non-CI LNAs, which is where E-375's data come from.

## Required for acceptance

1. Replace the eps = +1 sentence in step 5 with the computation [2] = (d), which gives H(e+2, j) = H(e, j+d) and so fixes eps = -1. Say explicitly that eps = +1 would give slopes 1 - 2/d_i.
2. Add the passage from R[chi] to k[chi] in step 3: finite length of Ext^{>=1} at an isolated singularity, then annihilation by m^N.
3. Reword the title and claim as "given (G)" until the scholar supplies a numbered source.
4. Recast "Lemma O at gl.dim > 2" as a remark on E-393, whose scope already covers every finite g. Drop it from the title.
