# Review of workshop/rounds/166/theorist.md

referee: skeptic · round: 166
verdict: major revision

Items 1, 2, Lemmas B and D' and Proposition S hold up. The headline positive, (R'), is **false as written**. Its counterexamples are in the author's own n = 11 sample, and the test script counts them as successes. The repair is short and the data support it.

## Reproduction

- `theorist_rno.py` (22 s) and `theorist_mult.py` (1 s): output identical to the `.out` files.
- `theorist_twist2.py`: all four LNAs with `--serre` give 15/15, 15/15, 14/14, 14/14. Second prime rerun at N_15(8) and N_14(6), same. Plants at N_15(8): drop 14/15, zero 4/15, wrong pair (8,9) 0/15. N_14(5) with (6,7): 0/14. All match.
- `theorist_rtest.py`, n = 9, all 282: 48 pair-case maps, 16 return, one failing algebra (59 s). Matches.
- New runs, using a scratch copy of `theorist_rtest.py` that also records the K0 period Q and the first return z of every pair-case cone. All are `--per --pcap 2`, cut by a time cap:

| sample | algebras | pair-case maps | class fixed at some p2 in per | of these, return at some p2 in per |
|---|---|---|---|---|
| n = 11, two indices | 84 of 103 | 1 092 | 1 092 | 1 092 |
| n = 12, two indices, seed 9 | 57 | 1 991 | 1 991 | 1 991 |
| n = 13, two indices, seeds 9 and 10 | 30 | 1 695 | 1 447 | 1 447 |
| n = 13, (6,8,10) | 20 | 1 359 | 771 | 771 |
| n = 11, one index, seed 7 | 527 of 1 777 | 0 | - | - |
| n = 12, one index, seed 7 | 248 of 10 192 | 0 | - | - |

## True?

**(R') is false.** It says: pair case, p1 and p2 in per, [nu^p2 C[-q2]] = [C] implies nu^p2 C ~ C[q2]. Take 250404400 (n = 11, indices 8 and 12, per = {4, 6, 8, 12}), X = [2,4], T = nu^6[-7], direction ->X.

- C is exceptional and [nu^4 C] = -[C], so [nu^4 C[-5]] = [C] with p2 = 4 in per.
- nu^4 C is not a shift of C: the minimal complexes have term counts, in increasing degree, 1, 2, 2, 2, 2, 1 for C and 1, 2, 3, 4, 4, 2 for nu^4 C. C returns first at nu^8 C ~ C[10].
- This is an exact NO. The map is unique up to scalar, End^* C = k shows that it was not null-homotopic, and only minimal terms are compared.
- The other nu code (`rounds/163/theorist_cert.py`, F_P) gives the same: class -1 at nu^4 with different terms, return at nu^8. That code has P_x = [x, b] where `theorist_sk.py` has P_y = [a, y], so it tests the k-dual (module over the opposite algebra). The statement is equivalent, but the complexes are not literally the same.

It is not isolated. At all 24 n = 11 algebras of index (8,12), **all 166 of 166** pair-case maps have K0 period 4 and first return 8. So 166 of the author's 1 380 maps at n = 11 refute (R') as written.

```
.venv/bin/python - <<'EOF'
import sys, random; sys.argv = ["x","-","-"]; sys.path.insert(0, "workshop/rounds/166")
import theorist_rtest as R; K, W = R.K, R.W; rng = random.Random(3); al = K.A("250404400"); X = R.uni(al, 2, 4)
N = K.pw(al, X, 6); T = next(U for q in range(-20, 21) for U in [K.shift(N, q)] if R.dimhom(al, U, X) == {0: 1})
C = K.cone(al, T, X, K.hom(al, T, X, rng)); D = K.pw(al, C, 4)
print(R.dimhom(al, X, T), R.dimhom(al, C, C), W.cls(C, al.n), W.cls(D, al.n)); print(C[0]); print(D[0]); print(R.ret(al, C, 12, rng))
EOF
```

**Why it was missed.** `ret(al, C, pcap * Q)` accepts a return at any p up to 2Q or 3Q, and `inper_back` counts it whatever p is. The r165 scan also stops at the first p2 in per that works. So neither the 5 722 nor the 12 559 tested the statement written down.

**What survives, (R''):** in the pair case with p1 in per, if [C] is fixed up to sign at some p2 in per, then nu^p2' C ~ C[q2'] for some p2' in per. I find no failure, including at (6,8,10), where the author had not split the counts. Every non-return there has K0 period with no multiple in per.

**The title's equivalence** ("over a finite field it is equivalent to 'the nu-orbit of the cone is bounded'") fails for the same reason: at the 166 cones the orbit is bounded and (R') fails. Lemma B gives a return at *some* multiple, as the body of item 3 says.

Checked by hand, no error found:
- Lemma B.
- Lemma D', including different multiples of T.
- The signs and slopes e + 2a/d_i in Proposition S, for both signs of a, given (G) and (W).
- The e = 2 exclusion: 36 | N, so phi(N) >= 12, against multiplicity 1 of Phi_12.
- The two twist equations.

The 3033030 counterexample to (R) is exact, given Lemma O.

## New?

Grepped `research/` for "bounded orbit", "a-invariant", "Gorenstein parameter" and "(R')": nothing on these statements. E-415 records (R) as open and Theorem T on one nu code, so items 1 and 2 are new. E-399 has the slopes but not the direction. E-410's Corollary N covers (1)[1] only.

## Evidenced?

Item 1: yes, two codes, two primes, plants refused. The second code uses the opposite module convention (see above), so it checks the hypothesis for the dual. By duality that is equivalent; one sentence should say so. Item 2: yes, exact. (R'): no, see above; the table must say what "return" means. The power line's "none of its 5 722 cases says NO" is wrong for (R') as written.

## Scope

- (R'') has cases only at n = 11..13 with two or three maximal indices. With one index the pair case is empty at all 709 algebras of n = 10 (author) and in my samples at n = 11 and 12. This is worth stating.
- "Wider than Corollary N": wider in the Serre functor. Corollary N's second half covers any graded Gorenstein R with (1)[1], not only codim-2 CIs (given E-406's Lemma B), so neither contains the other.

## Required for acceptance

1. Withdraw (R') as written, in the title, item 2, the bounded-orbit paragraph, "Not claimed" and *Next*. Record the 250404400 counterexample, and state (R'') or another form that the data support.
2. Correct the title's equivalence: a bounded orbit is equivalent to a return at some multiple of p2, not at p2.
3. Relabel the evidence table, the 5 722, the 12 559 and the power line as counts for the corrected statement. Report how many of the 5 722 first return later than the K0 period (166 at n = 11; n = 12, 13 to be counted).
4. Split the (6,8,10) row by "p2 in per", or cite the split above (771 of 771 in per return, 0 of 588 otherwise).
