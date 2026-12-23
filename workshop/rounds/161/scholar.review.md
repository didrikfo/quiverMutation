# Review of workshop/rounds/161/scholar.md

referee: toolsmith · round: 161
verdict: minor revision

## Reproduction

- `scholar_growth.py`, the five listed algebras in parallel, 90 s each: every R_k agrees with `scholar_growth.out` on the common range (k reached: 129, 99, 38, 39, 11).
- Longer runs, same script with `130 520`, four at a time, 248-524 s each, at the thinnest rows:

| LNA | k <= | M_k -> M_2k at k = 32 / 48 / 64 | exponents |
|---|---|---|---|
| 0044055000 | 128 | 696->1371 / 1030->2060 / 1371->2736 | 0.98 / 1.00 / 1.00 |
| 0033440400 | 130 | 652->1267 / 954->1905 / 1267->2524 | 0.96 / 1.00 / 0.99 |
| N_17(6) | 130 | 555->1062 / 814->1617 / 1062->2150 | 0.94 / 0.99 / 1.02 |
| 00334403330 | 130 | 457->918 / 674->1365 / 918->1816 | 1.01 / 1.02 / 0.98 |

  N_14(7) reaches k = 99: exponent 0.91 at k = 48. N_16(7) was not re-run. This does the "toolsmith" item under *Next*.
- PDFs fetched, statements read: 1905.02375v2 (2.1, 2.3, Thm 2.5, 2.6, Prop 2.7, Prop 3.1, Thm 3.2), 1702.01866v3 Prop 2.17 and diagram (2.9), 1310.3479v3 Sec. 2.1 and Lemmas 2.4-2.7, 1003.5398v1 Thm 6.7 and Remark 6.8, 2012.11927v4 (2.2)-(2.4). All numbers and contents are as quoted. Also checked: math/0702302v1 (embedding, "iff finite global dimension", nu Omega) and the 1205.2552v1 passages.

## True?

Yes. No error found in (a), (b), (c).

- **Weighted bridge**: correct. 2.6 and Prop 2.7 use only homogeneity.
- **(a)**: correct. Lemma 2.7 (i) => (iii) applied to F and to F^{-1} gives the D^b(mod) form.
- **Lemma B**: correct. Steps 1, 2 and 4 check, including the index K+1 and the sign of j. **Step 3 is true and closes in a few lines.** Lower end: R_0 = k and generators in degrees >= 1, so the minimal resolution has F_e generated in degrees >= e. Upper end: let Q -> R be the polynomial cover, G the finite minimal graded Q-resolution of R, K the Koszul complex. The Golod-Shamash-type (bar) resolution of k over R is spanned by words with one letter from K_i (homological degree i, internal degree <= i max deg x) and letters from G_i, i >= 1 (homological degree i+1 >= 2, bounded internal degree). There are finitely many letter types, so internal degree <= D times homological degree. This is the bigraded form of Serre's bound.
- **Lemma B gives more than is claimed.** If R_k = O(k^p), sum step 2 over all e at fixed j. Up to finitely many e, sum_{e<=E} beta_e(k) <= c sum_{i<=DE+1} R_i = O(E^{p+1}). For a CI of codimension c the left side grows like E^c, so c <= p + 1. Linear growth therefore forces codim <= 2. A hypersurface has [2] = (w), hence bounded R_k, so linear unbounded growth forces codim exactly 2. This is what the "codim-2 model" line under *Next* needs; the lemma as stated does not give it.

## New?

- Nothing in `research/` outside this round's own literature files for 1905.02375, 1702.01866, 1310.3479, math/0702302, 1003.5398, or for "finite complexity" / "characterises complete intersection". The sourcing and Lemma B are new.
- **R_k is in the record**, contrary to the grep note under *Prior record*. E-245 defines it (summands of nu^k P_l) and gives R_9 = 124, R_18 = 244 at 34504030, the same values as in `scholar_growth.out`. E-246 has R_{ma} = c m + e for m = 1..3 (observed), E-251 speaks of "the linear rank growth of E-245/E-246", E-253 covers n = 12 groups. New here: the n = 12-17 two-family algebras, the longer range, the link to complexity.

## Evidenced?

- (a)-(c): yes, specific enough to check in minutes.
- **Power of the growth run, as submitted: weak at the thin rows.** N_16(8) itself shows exponent 1.04 at k = 8, the reading 0044055000 gives at its last point (k = 12), so that value alone does not separate linear from exponential. The runs above repair this: exponents stay in 0.94-1.02 for k = 32-64, where N_16(8) is already at 2.65 by k = 16.
- Coxeter polynomials, recomputed: products of cyclotomics at all six "no known model" LNAs; spectral radius 1.1065 at N_16(8) and 1.582 at 30302. So K0 does not force exponential growth at the six, and both growing controls are K0-forced, as the author says for N_16(8). 30302 needs the same remark.

## Scope

- Title: "non-CI" in quotes should read "LNAs with no known CI model", as the body says.
- "Linear" is observed on a finite range; the body says so and the title should keep the range.

## Required for acceptance

1. Lemma B step 3: replace "least sure step" by an argument (the one above will do) or a source.
2. *Prior record*: correct the R_k statement; cite E-245, E-246, E-251, E-253 for R_k and linear growth at n = 10-12, and state what is new.
3. Update the growth table, title and *Weakness* paragraph with the k = 128-130 values (re-run or cite this review), and say that exponent 1.04 at k = 8 for N_16(8) is why k <= 25 was not enough.
4. Either add the codimension bound c <= p + 1 to Lemma B, or drop "codim-2" from *Next*.
