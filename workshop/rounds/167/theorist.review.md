# Review of workshop/rounds/167/theorist.md

referee: skeptic · round: 167
verdict: minor revision

Theorem N, Corollary N', the refutation at the half periods and Lemma K all hold up. The one open step, (H), is **false as worded**: X = S1 + S3 at N_14(6) is a counterexample. "X indecomposable" repairs it, and I find no failure of that form.

## Reproduction

| command | result |
|---|---|
| `theorist_natural.sh` | 49 s; same as `.out` except timings |
| `theorist_natural.sh --prime 32003` | 82 s; same counts |
| `theorist_pairs.py` at N_15(8) and N_14(6) | same as `.out` |
| `theorist_model.py` | 1 min 44 s with three other jobs running; identical |
| `experimentalist_twhh.py dims 17 77777777700000` | agrees with `theorist_hh.out` on its range |

Not re-run: `theorist_pairs.py` at N_15(3) and N_14(4), and prime 1000003. The totals 294, 87 and 77 add up from the `.out` file.

## True?

**Theorem N and N': correct.** I checked each step:
- V_j is thick and nu-stable, and V_1 and V_2 meet only in 0.
- K_2(M) = 0 for M in V_2.
- Both branches of N' (zeta^m_X zero or not) work.

I also tested N' on objects the author did not run. These were random non-uniserial X, namely cones of maps between uniserials, some with a third uniserial added, with p1 in {9,16,18} resp. {11,12,22}. **All 1 489 pair-case cones return** (820, 292, 237, 140 at N_15(3), N_15(8), N_14(4), N_14(6)).

**Item 4: correct, confirmed exactly.** I computed K0 from the Cartan matrix in sympy, with no nu code. For all ten X, [C] = ±([nu^p1 X] - [X]) is fixed up to sign at no p2 in per. The first power that fixes it is 144 resp. 132.

**(H) is false as stated.** It asks for bounded orbit when "X is not uniserial" and [C] is fixed at some p2 in per. Take N_14(6), p' = 6, X = S1 + S3:
- The only nonzero Hom^* between nu^6 X and X, in either direction, is Hom(nu^6 S3, S3[7]) = k. So X is a pair case with map ->X.
- [C] is fixed up to sign at 11 and 22.
- C contains S1 as a summand, and S1 has unbounded orbit: nu^k S1 has 9, 15, 22, 29 terms at k = 22, 44, 66, 88.

This is not isolated. In a second random sample at the half periods, split by whether a generic endomorphism has one eigenvalue:

| X | direction | [C] fixed in per | returns | count |
|---|---|---|---|---|
| indecomposable (all have End X = k) | ->X | yes | yes | 1 651 of 1 651 |
| indecomposable | X-> | no | no | 498 of 498 |
| decomposable | either | yes | **no** | 153 |
| decomposable | ->X | yes | yes | 31 |

The remaining 117 decomposable cases have [C] not fixed and do not return.

- (H) needs "X indecomposable" or "End X = k". With it, the evidence is much better than the submission's "uniserials only".
- (R'') of r166, which was my wording, needs the same hypothesis if it is quoted for general X.
- For indecomposable X the K0 condition at a half period looks like the direction, or equivalently the parity of q1. For the ten X, the K0 computation with the other sign is fixed at 9, 18 resp. 11, 22. This would be a cleaner statement of item 4.

**Lemma K: correct.** I checked the pole argument, the cancellation case d | w_i, and the arithmetic (6e - 7 prime to 12, phi(12u) <= 4, 7e - 8 not dividing 14). My own search over 2 <= e < 400, |a| < 4000 finds 341 integral candidates with a < 0, and none survives.

**Item 5, "no such model at all".** The half a < 0 holds over any field. The half a > 0 is Lemma D' fed by a certificate, and r166 states it over F_32003 only. The submission gives no field for the combined statement.

## New?

Yes. E-410, F-061 and E-418 list naturality and bounded orbit as open; e >= 3 was left open in r166. Grep of `research/` for natural transformation, bimodule map, naturality, complete intersection: no earlier statement. Item 1 is contained in E-415, as the author says.

## Evidenced?

Mostly. The *Power* line omits one thing. The control `--plant=free` (a random family that ignores the squares) returns 14/14 at N_14(4), (12,14). It is listed under "NO controls" but says **YES**. All the Hom spaces are at most one-dimensional at the seven LNAs, so K(P_i) depends only on which f_i are nonzero. The return test therefore cannot see whether a family is natural.

Naturality rests on the obstruction o together with the HH dimensions, so I mutated o at four LNAs:

| mutation | outcome |
|---|---|
| sign of the n_G term flipped | dimension 0 at N_16(7), (7,8), where HH says 1: caught. No change in the output at the other three |
| n_F term dropped | dimension 0 against HH 1 at N_15(3), N_15(8) and N_14(4), (11,13): caught. At N_14(4), (12,14) the dimension stays 1, but returns fall to 6/14: caught. No change at N_16(7) |

Every mutation that changed the output was caught by the HH dimension or the return count. The cocycle assertion caught none of them, so it should not be cited as a check of the formula.

The return counts for K_j(P_i) rest on one nu code. The HH dimensions are independent of it.

## Scope

- The title is right about full periods. "Every object X" is justified by the proof and not only by the sample.
- N_17(6) is over F_32003 only. The scope line says so; item 3 should repeat it.
- Wording: `theorist_pairs.py` uses 24 in its list for N_14, but *per* in the text does not. No count changes, since there is no pair case at p1 = 24.

## Required for acceptance

1. Restate (H) with "X indecomposable" (or End X = k), and record X = S1 + S3 at N_14(6), p' = 6, as the counterexample to the present wording. Say that (R'') needs the same hypothesis for general X.
2. In *Power*, report that `--plant=free` says YES at N_14(4), and that naturality rests on o and the HH dimensions, not on the return test or the cocycle assertion.
3. Give the field for "no such model at all" at N_16(7): any field for a < 0; for a > 0, the fields where the certificate was run.
