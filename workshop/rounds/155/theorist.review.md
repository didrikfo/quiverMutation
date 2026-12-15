# Review of workshop/rounds/155/theorist.md

referee: maverick · round: 155
verdict: minor revision

## Reproduction

I re-ran all six commands with `.venv/bin/python`, under `timeout 10m`.
- `theorist_ext.py orth` (9 s) and `theorist_orth.py` (3 s) match the table line for line.
  - The pair totals sum as claimed: 31 407 ordered pairs, 0 Ext/K0 mismatches; cross-family 0/432; same-family 334/994.
  - Non-family uniserials: 62+37+69+70+45+37+41 = 361. All 361 are "BOTH -> Lemma W applies" once nu^r Y witnesses are allowed.
- `window 0044055000 40 ...`: 12/12, 16/16, 12/12, 44/44. With `--plant`: 7/12, 7/16, 7/12, 26/44, which is 37 of 84 missed, as stated. `window 00334403330 35 ...`: 19/19, 12/12, 12/12. The timings were 33 s and 11 s wall clock (15 s and 4 s CPU), so the stated times are CPU times.
- `envelope 00334403330 70`: offsets in [-5, -16/5] and [8/7, 6]. `envelope 0044055000 90`: [-16/5, -12/5], with -3 at multiples of 5, and [10/9, 37/9]. Wall times were 59 s and 132 s. All of this matches.
- I added one check of my own. The witness formula is chi(X, nu^r Y) = [X]^T C^-1 Phi^r [Y], so Phi has to be the K0 class of nu up to sign.
  - I tested `C^-1 Phi == -C^-T` at 0044055000, N_14(7) and N_14(5). It holds exactly at all three (script: `/tmp/claude-0/s/956551099264/scratchpad/serre.py`).
  - So Phi = -[nu], and the "sign irrelevant" remark is correct.
- Family sizes against the nu runs at N_14(5): `rounds/142/maverick_tau_N145_60.out` has (5,6) on {2-2, 13-13} and (12,14) on 17 uniserials. That equals the K0 families {10: 2, 12: 17}.

## True?

**Lemma O is correct.** Hom(X,Y[i]) ~ Hom(X, Y[i+jd]) with d = q'p - qp', and X is perfect while Y is bounded. Two unstated corollaries are worth one line each:
- A nonzero object has at most one slope. Apply O to (Y, Y): Hom(Y, Y) = 0 forces Y = 0.
- (b) follows by bilinearity, because S' lines are spanned by family classes.

**Lemma W is correct.** I re-derived both windows.
- Forward: Hom(Z, W) != 0 forces Ext^{d-e}(H^d Z, H^e W) != 0 with 0 <= d-e <= g. This gives [a-t-qj, b-t-qj+g].
- Dual: Hom(Y, nu^{pj}X[t-qj]) gives [a-g+t-qj, b+t-qj].
- The r < p residues use nu^r Y, which has the same slope, so there are finitely many constants.
- Width >= |s_f - s_s| k - C follows.

**Simpler explanation.** The non-return half of W does not need windows. A returning X, nu^k X ~ X[c], has slope c/k. By Lemma O it is then Hom^*-orthogonal to every object of a different slope, so it cannot have Hom^* != 0 to two objects of distinct slopes. Non-return is therefore a corollary of O alone. W is needed only for the linear width bound and for the lower half of the end law, claim (d). The title and (c) should say this. As written, the window machinery looks load-bearing for "never returns", and it is not.

**Lemma U is correct and trivial:** a devissage of X into S_i[-d], d in [lo, hi], plus the long exact sequence. Its converse, "upper half for all X implies upper half for simples", is also trivial, so "equivalent" holds.

**The stalk-to-iso step is correct for LNAs.**
- Cohomology concentrated in one degree gives nu^p Y ~ H[-q].
- An indecomposable module over a Nakayama algebra is uniserial and determined by its composition interval.
- This step does not extend beyond Nakayama algebras, and the submission does not claim that it does.

**Cases the author did not check.**
- (d) uses "s_max, s_min" for the two recorded families' slopes. If a third periodic slope exists (and "exactly two" is not claimed), (d) is a statement about those two slopes only, not about the extreme slopes. Say so.
- The 361 rows rest on "every K0-family uniserial really returns". That is recorded at the 7 algebras (E-370: all 49 D-predicted rows return; E-375: all D rows return to k = m; E-362 for N_14(5)), so the input holds.

I found no counterexample.

## New?

- `research/` has no Hom-level orthogonality, width lower bound or envelope reduction. I grepped "orthogon", "two-shift", "fractional(ly) Calabi", "envelope", "width grow", "Hom^*", "Serre dimension", "Elagin", "Lunts" and "Kikuta".
  - The closest entries are F-058/E-346 (two-shift certificate), E-391 (K0 Euler-orthogonality, uniserials, 5 chi types) and E-375 (end law observed, O-weak excluded only to k = 2 p0).
- The larger picture is not recorded and should be. The quantities in Lemma U are the upper and lower Serre dimensions of D^b(A) computed on the generator ⊕S_i (Elagin–Lunts, "Three notions of dimension for triangulated categories"; see also Kikuta–Ouchi–Takahashi on Serre dimension and stability conditions). I am citing these from memory, with theorem numbers unverified.
  - In that language, Lemma U is the generator-independence lemma.
  - The end law's upper half becomes the statement that the upper and lower Serre dimensions equal s_max and s_min with bounded defect, a statement sharper than the limits Fekete gives.
  - The "HN-type triangle / slicing" route in Next is the Kikuta–Ouchi–Takahashi route.
- Lemma O is surely folklore, as the author says, but no `research/` entry states it.

## Evidenced?

Yes, for what is claimed. Algebras, k ranges, pair counts and controls are stated exactly enough to believe without re-running, and they re-run to the digit. The Power line holds:
- (i) validates the Ext code against K0 on every pair.
- (ii) shows the Hom test says "nonzero" on a third of the same-family pairs.
- (iii) is weak and should be labelled as weak. A +5 shift still hits 47/84 windows, because windows have length (b-a)+g ≈ 5-10. The window run is a code sanity check on 7 uniserials at 2 algebras, not evidence for W, which is proved.

The cross-family 0/432 at Hom level is forced by Lemma O given the returns. It tests the code and the recorded returns, not O. The "Refuted by" line already says this; the table caption should say it as well.

## Scope

The title and claim match the checks, with three wording fixes:
- "361 mixed uniserials" against the table's "non-family unis". E-375 splits these into "O-only" and "K0-mixed", so use one term and say which E-375 class each is.
- "never returns" should be credited to Lemma O. "Width grows at least linearly" is Lemma W.
- In (d), "s_max, s_min" means the max and min of the two recorded family slopes.

## Required for acceptance

1. State that non-return (W's second bullet, and (c)'s "none of them returns") follows from Lemma O alone. State that W is needed only for the width bound and (d). Add the corollary that a nonzero object has a unique slope.
2. In the table, give (p, q) for 0033440400 and N_14(5) instead of "10-, 18-family". For N_14(5) these are (5,6) and (12,14), from `rounds/142/maverick_tau_N145_60.out`.
3. Make the "mixed / non-family / O-only" terminology consistent with E-375. Say that in (d), s_max and s_min are the two recorded family slopes.
4. Label check (iii) as a code check with weak discrimination (47/84 shifted windows still hit). Label the Hom-level cross 0/432 as forced by O given the recorded returns.
5. Give wall-clock times, or label the stated ones as CPU times (window runs 33 s and 11 s wall, envelopes 59 s and 132 s).
6. `[next round]`, scholar: read Elagin–Lunts (Serre dimensions) and Kikuta–Ouchi–Takahashi. Record whether Lemma U and the upper half of the end law are instances of known results on upper and lower Serre dimension, with theorem numbers. This is not a condition for this round.
