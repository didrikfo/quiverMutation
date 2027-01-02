# Experiments

Runs made, newest first, with parameters and outcome — including runs that found
nothing, which are recorded precisely so they are not repeated. See
[`README.md`](README.md).

---

## E-430 — H-010 (maverick): blocks of r >= 3 relations, tilting walks (J = 0): the end factor beta is an r x r determinant read off the relations, beta is the product over overlap blocks (proved, all n), and at n = 7, 8, 9 it decides exactly which rows an interior tilting walk makes almost separate (160 of 160 let through at n = 9 lower; not exact at n = 10, 3 of 569 missed); for three relations an isolated block is let through iff t1 = s3 + 1 and (u, m, q, w) is in four families up to mirror (seven conditions), lengths <= 15 only
*2027-01-02* · **`workshop/rounds/171/maverick.md` (`maverick_rule.py`, `maverick_walk.py`)** · *workshop round 171, maverick, refereed by scholar (accept; "five families" corrected to four up to mirror, seven conditions)*

Scope: J = 0 tilting walks, interior in E-412's sense, target almost separate. Rule and block product: all n, all r (proof in the submission, referee checked line by line and on 1 499 random rows n = 10..18, 0 failures). Three-relation list: 59 787 blocks of length <= 15 (referee: 482 734 blocks to length 22, 0 disagreements). J != 0 beyond depth 4 not done (one gate-only run: no power). Lowering to intermediate overlap >= 2 and r >= 4 not covered.
Result: (1) for r <= 2 the determinant has one term fewer than for r >= 3 (a feedback term), so F-062's pair formula does not extend as it stands. (2) Row excluded by beta (not a product of [k]'s) never becomes almost separate by an interior tilting walk (a theorem; 0 of 35 at n = 7, 0 of 33 at n = 8 with a block of >= 3). (3) (1:3)(2:6)(3:7) = 36700000 lowers to 00300020 in 14 tilting steps: E-025's "frozen" reading was a depth artefact; the companion (1:5)(2:6)(3:7) has beta(1) = 0 and stays excluded. Note: the quoted phrase is H-010's caveat, not E-025's text; F-022's qualification needs the same amendment.
Power: NO side true and observed (excluded rows do not lower); planted error (drop the feedback term) caught in 386 of 386 rows with a block of >= 3 at n = 9 and 0 of 1 044 others; referee: 859 of 859.
Reproduce: `workshop/rounds/171/maverick.md` *Reproduction*.

## E-429 — H-033 (skeptic): at N_16(7) a planted non-natural family (natural family set to 0 on one of 5 blocks) is refused by the obstruction o and by the return test (5 of 5); `--plant=free` at the eight LNAs of E-419 was a rescaling of a natural family (its YES was correct); at 0033440400, 00334403330, 0044055000 generic non-natural families pass squares, o = 0 and the return test (20 of 20 per row, >= 19 certified non-natural by dim HH = 1), so no test of Theorem N has power there; the string guard refuses 112 of 112 one-digit misspellings of N_16(7), the unguarded check says HOLDS at 14 of the 87 that name another algebra
*2027-01-02* · **`workshop/rounds/171/skeptic.md` (`skeptic_family.py`, `skeptic_hh.py`)** · *workshop round 171, skeptic, refereed by toolsmith (minor revision; response did 3 of 3)*

Scope: full-period pairs of E-419; F_P and F_32003; "generic" = outside a proper subspace; guard at N_16(7) only, 40 s cap (43 undecided in the kept run, depends on load). Half periods, step (H), Q, misspellings at other LNAs not covered. One obstruction implementation (E-419's).
Result: the Power lines of E-419/E-422/E-423 hold at the eight LNAs (return test accepts exactly the natural support, up to rescaling) and fail at the three LNAs with dim Hom > 1, where (V3) fails; no consequence for Theorem N at the eight LNAs.
Power: the submission is the NO control (table of plants in the submission).
Reproduce: `workshop/rounds/171/skeptic.md` *Reproduction*.

## E-428 — H-033 (theorist): at N_14(4) and N_14(6), p' = 6, Hom^*(T_1 X, X) = k for every exceptional X in row b (proved from finite checks over F_32003, F_1000003, F_P; not Q, Lemma H2 mod p only); the open step f o T'f != 0 is equivalent to cone(f) being a shift of one E_m, is proved when Hom^1(T'X, T_2 X) = 0, and held on every row-b object seen, but the sample is 70 distinct objects = 6 nu-orbits (+1 from a walk), the proved case covers 2 of 7
*2027-01-02* · **`workshop/rounds/171/theorist.md` (`theorist_bimod.py`, `theorist_rowb.py`, `theorist_distinct.py`, `theorist_orbits.py`)** · *workshop round 171, theorist, refereed by experimentalist (minor revision; response did 3 of 3; Lemma H2 over Q and the referee's own walk counted up to nu not done)*

Scope: N_14(4) = 444444444400, N_14(6) = 666666660000, p' = 6 only; X with End^* = k, Hom^*(nu^6 X, X) total dimension 1, Hom^*(X, nu^6 X) = 0. Two-way X excluded (statement false there, E-423). (H'2) not proved; referee's 79 cases from a second generator gave no counterexample.
Result: Theorem H1 (K_1(X) is the sum of shifts of E_i and E_{i+5}); Lemma H2 (T'K_2 ~ K_2 as bimodules; ISO at primes 2, 3, 5, 7, 65521, 10 of 10); Proposition H3; Proposition H4 (four equivalent forms of (H'2), form (4) from the referee); open step (N) stated. No claim beyond the scope.
Power: bimodule test says NO at N_14(5) and at wrong (p', m); planted zeta_2 = 0 gives NO; the f := 0 plant fails trivially (tests the code only).
Reproduce: `workshop/rounds/171/theorist.md` *Reproduction*.

## E-427 — H-034 (scholar): Lemma N' (for a gate-admitted, library-accepted step with no redundant relation out of i, `reduce` never raises and returns a child isomorphic to the pre-`reduce` child), all 17 recorded `reduce` raises of E-404 are at gate-refused steps (cycle upstream of i), 0 of 367 gate-admitted raised; R steps are Theorem S for the opposite algebra; over Q, relative to the code reading of E-404 (SUPPORTED, not proved)
*2026-12-31* · **`workshop/rounds/170/scholar.md` (`scholar_notecheck.py`)** · *workshop round 170, scholar, refereed by theorist (accept, no required items)*

Scope: steps the library performs by default (`isMutable` true, `mutateAtVertex` does not refuse), F and R side, over Q, uniform relations of length >= 2, finite-dimensional parent. Relative to E-404's code reading (Theorem S), not redone; Happel 1988 not read. Lemma N' needs no relation starting at i to be redundant; it does not cover `allowCyclic=True`, `allowCycleAbove=True`, characteristic p (false over F_2, E-404) or J != 0 steps.
Result: correction of the record: H-034 and STATE placed the 17 of 618 raises at gate-admitted cyclic parents; they are all at gate-refused steps. Check (random parents of 6-8 vertices with one 2-cycle, 3 x 8 000 draws): 0 raises at 45 887 gate-admitted and 2 703 gate-refused steps without a redundant relation out of i; 3 of 631 with one; 1 019 of 28 786 with a cycle upstream. Referee's own family: 0 raises in 22 207 steps meeting the hypothesis. Literature matched in the sources: Ladkani 1001.4765v1 Cor 2.5 (tilting half of the R duality), Fosse 2112.08129v2 Thm 3.1 (printed rule; left case only "entirely dual", unnumbered), Darpo-Iyama 1702.01866v3 Prop 2.17 replaces Happel's Serre-functor statement, whose own number stays UNVERIFIED (2312.07323v2 cites [Hap88, I.4.6]).
Power: where the hypothesis fails `reduce` does raise (1 019 of 28 786 with a cycle upstream; 3 of 631 with a redundant relation); planted cyclic E-386 (c) raises and stops raising when the redundant relation is removed.
Consequence: H-034 stays a hypothesis of the library reading but has no open step besides this one; conference 172 may close it. The wording "whenever `reduce` returns; it always returns on a reduced parent" replaces "always".
Reproduce: `workshop/rounds/170/scholar.md` *Reproduction*.

## E-426 — H-010 J != 0 (maverick): at n = 8, K = 4, 8 of 24 J != 0 steps keep the end discriminant D (chi changes) and 16 divide Delta by the factor of one (3,3) pair block; the gate-only walk 330300 -> 020300 (almost separate) in 6 interior steps with one J != 0 step; Delta(row) = beta(x) beta(1/x) (identity, all n)
*2026-12-31* · **`workshop/rounds/170/maverick.md` (`maverick_jstep.py`)** · *workshop round 170, maverick, refereed by toolsmith (accept; ledger wording: "four other multipliers at 10 steps"; F-062, stated for J = 0, stands)*

Scope: gate-admitted interior steps. n = 8, K = 4: all 24 J != 0 steps; n = 9, K = 4: random 250 of 1 430 rows, 10 isolated pairs; n = 10, K = 4: 9 hand-chosen isolated pairs; 215 changing links n = 7, K = 4: all rows. Walks with one J != 0 step; J != 0 steps first met beyond depth 4 not covered.
Result: (1) D does not change by one rule at J != 0: n = 8 gives 8 keeps, 16 divisions by 1/Delta(33); n = 9 gives other multipliers at 10 steps. (2) `330300` (pair block with a bystander, not an isolated pair) reaches the almost separate `020300` by [2, -7, 2, -4, -2, 7] with only the 4th step J != 0 (also with free vertices, n = 13); `lnaMoves.localMutationSequences` finds it at 6 steps, none at 5; referee confirmed by own determinants. So E-412's Lemma 1 (every chi_pq preserved) fails at J != 0, and H-010 as a statement about gate-only walks has a counterexample; F-062 (tilting, J = 0) is unaffected. No isolated pair tested (n <= 10, K = 4) lowers after a J != 0 step. (3) The 215 changing links are all J = 0. (4) Identity: D = beta beta' (off-diagonal minors of the padded matrix, Desnanot-Jacobi), Delta = beta(x) beta(1/x); 622 rows n = 4..8, 0 failures. The Coxeter-key guard or `refuseNonTilting` removes every J != 0 step seen.
Power: all 1 680 J = 0 steps at n = 8 keep D (YES control); J != 0 steps change chi 74 of 74 times; planted x^n for x^(n+1) fails 622 of 622.
Reproduce: `workshop/rounds/170/maverick.md` *Reproduction*.

## E-425 — H-024 / F-055 (experimentalist): the Cartan-lattice test separates the 140 pair and all 7 q_S-carried pairs of E-398 with an interval bound (no float in the verdict); for 4 of the 7 the NO follows without q_S from the parity of C(x,x) on a rank 2 or 4 cyclotomic eigenlattice, constant on each quipu class of the 4 whole key groups (1 234 LNAs, n = 12), not finer than q_S there
*2026-12-31* · **`workshop/rounds/170/experimentalist.md` (`experimentalist_*.py`)** · *workshop round 170, experimentalist, refereed by skeptic (minor revision; response did all required items)*

Scope: n = 9..12; E-292's 20 cross pairs (the 140 pair, the 7 pairs, 12 control pairs) and 20 within-quipu controls; one pair per key group for the full search; parity certificate on 4 whole key groups (sizes 54, 372, 754, 54) of 4 of the 7 pairs. Domain as F-055 (S of signature (n-1, 1)); not covered: lam < 1.5 on the NO side, singular S, GL_n(Z)-conjugacy of Phi for the 8 pairs.
Result: verdicts already on record (E-269, E-292, E-398); new: the interval-bounded enumeration (the 140 NO rigorous up to code correctness) and the q_S-free parity certificate for 4 pairs; the 140 pair and the three n = 11 pairs have no small certificate (full search, or q_S at n = 11).
Power: NO on 12 of 12 pairs with non-conjugate Phi, YES on 20 of 20 derived-equivalent controls with |det R| = 1; with the enumeration bound scaled by 0.999 / 0.995 / 0.99, 19 / 6 / 3 of the 20 controls stay YES (false NO 1 / 14 / 17): the controls catch a bound 0.5 to 1 % too low, not 0.1 %. (The first plant, factor 1/2, was vacuous.)
Consequence: F-055 stands; H-032's Cartan-lattice test adds no new separation. 
Reproduce: `workshop/rounds/170/experimentalist.md` *Reproduction*.

---

## E-424 — T10 / F-057 at n = 12: the Coxeter-key guard admits a planted J != 0 step exactly when the key is kept (5 recorded + 11 new plants at about 4 sites, SNF(C + C^T) changing), refuses 812 of 828 labelled plants (all key-moving), and one crossing runs in the new direction, tail 12 -> 20 (4040033030, no LNA found on the far side); `refuseNonTilting` refuses all 828 (time-capped samples, labelled plants, no rate)
*2026-12-31* · **`workshop/rounds/169/skeptic.md` (`skeptic_*.py`)** · *workshop round 169, skeptic, refereed by toolsmith (minor revision; response did 3 of 3 required items, the count of distinct sites among the 812 not done)*

Scope: n = 12 (side runs n = 9-11); parents are nodes of random J = 0 F/R walks (length <= 22) from random LNAs; one gate-admitted J != 0 plant each; 828 plants along walks are not independent. LNAs with a relation of >= 10 arrows not sampled; 3 of 14 n = 12 runs lost to the time limit; no depth-8 walk.
Result: the guard is a working key test and only a key test; it carries no information on J beyond the key (|det(C + kC^T)| = |chi(k)|, so the battery change is a consequence of the key move). The YES is a rediscovery of E-323/E-379; new: 11 plants, the crossing 12 -> 20, and three of the four sites joined to an LNA by mixed F/R walks (2040033030 -> 0400330030 in 4 steps; 3033040000 reaches 9 LNAs; the reported LNA name in one table row was wrong and is corrected to 3023304002).
Power: the guard says NO at 812 of 828 plants (labelled), exactly the key-moving ones by an independent key code; admits 1 798 of 1 798 J = 0 steps with the battery unchanged; `refuseNonTilting=True` refuses 828 and none of the 1 798.
Consequence: F-057 stands (scope widened by one direction at n = 12); `refuseNonTilting` default stays off (decided 140). Thread T10 stays closed for depth 7; depth 8 not approved.
Reproduce: see `workshop/rounds/169/skeptic.md` *Reproduction*.

## E-423 — H-033 step (H): Theorem H (half period of N_15(3), N_15(8) for X with End^*(X) = k and Hom^*(nu^p X, X) = k, any Hom^*(X, nu^p X)), Theorem A (maps X -> nu^p X[-m] have no cone of bounded orbit for indecomposable X outside V_1, V_2, with direction T_j -> id), Lemma R; at p' = 6 of N_14(4), N_14(6) two steps are not proved: Hom^*(T_1 X, X) = k and f o T'f != 0, and both fail for two-way X (65 of 118 two-way cases do not return); N_14(5) row b empty
*2026-12-31* · **`workshop/rounds/169/theorist.md` (`theorist_*.py`)** · *workshop round 169, theorist, refereed by experimentalist (minor revision; response did all 4 items; Lemma R and the two-way run were added after the review and are not refereed)*

Scope: proofs resting on recorded finite checks (Theorem T in E-415, Theorem N hypothesis in E-419: F_P, F_1000003, F_32003, and now Q by E-422); frozen table (`theorist_frozen.md`, file times only evidence of freezing) at six LNAs, uniserials plus 250 random non-uniserial X at N_14(7); one nu code. Not covered: (H) at p' = 6 as a proof; X with End^*(X) != k; two-way X.
Result: the frozen table met no counterexample; the identity f o T'f = c zeta_X is not proved (Hom^*(T_1 X, X) has dimension 2 in row b at N_15's). Referee: no gap in Theorems A, H or Proposition P; reproduced; the statement "outside V_1 never returns" at N_14(5) corrected to "outside V_1 and V_2".
Power: zero map in place of f: 0 of 38 row-b cones return; T'K ~ K test says NO at 34 of 34 N_14(5) row-d uniserials; the test sees that f is nonzero, not that it is natural.
Consequence: H-033 (H) is proved for exceptional X at the N_15's and open at the N_14's (two named steps). H-033 stays OPEN.
Reproduce: see `workshop/rounds/169/theorist.md` *Reproduction*.

## E-422 — H-033 Q step: the hypothesis of Theorem N holds over Q (hence over every field) at N_15(3) (dims 1, 1; returns 15/15, 15/15) and at the seven other LNAs of E-419: 32 of 32 rows equal the F_P rows, every pivot +-1; half periods not covered, return test does not see naturality
*2026-12-31* · **`workshop/rounds/169/toolsmith.md` (`toolsmith_*.py`)** · *workshop round 169, toolsmith, refereed by skeptic (accept; re-runs at primes 5, 7, 11, 13 found nothing)*

Scope: hypothesis of Theorem N at N_15(3), N_15(8), N_14(4), N_14(5), N_14(6), N_14(7), N_16(7), N_17(6), the pairs of E-419; exact rational run of E-419's algorithm plus a second code (returns, dim HH). Theorem N's proof is E-419's and was not re-checked. Not covered: half periods, step (H), the three LNAs 0033440400, 00334403330, 0044055000.
Result: "not Q" in E-419's title is removed for the full-period statement: the F-entry candidate E-419 is no longer blocked by the Q check. Every number inverted in the exact run is +-1, so ranks agree over every field (this argument was checked by the referee).
Power: wrong pairs return 0/15 (N_15(8) (9,11)x(8,9); N_16(8)); zero map returns 0/15; a planted obstruction error gives dim 0 where the bimodule code says 1; 4 of 4 wrong strings refused; `--plant=free` still says YES (the return test does not see naturality).
Consequence: E-419's "(F_P, F_1000003, F_32003, not Q)" is superseded for the hypothesis; conference 172 writes the F-entry at its scope or retires it.
Reproduce: see `workshop/rounds/169/toolsmith.md` *Reproduction*.

---

## E-421 — Interior tilting sequences (J = 0) preserve the end discriminant D = chi_10 chi_01 - chi_00 chi_11, a product over overlap blocks: a row with an isolated relation pair of any overlap >= 2 never becomes almost separate, at every length and margin; the b = c = 0 lemma holds for all n (tilting mutations only; overlap m >= 3 to an intermediate 2..m-1, J != 0 steps, blocks of >= 3 relations open)
*2026-12-29* · **`workshop/rounds/167/maverick.md` (`maverick_*.py`)** · *workshop round 167, maverick, refereed by theorist (accept; proofs checked line by line, re-runs matched, independent code 0 failures)*

Scope: tilting mutations only, interior in E-412's sense; all n, margins, (l1, l2, m >= 2), other relations meeting the pair in <= 1 arrow. For m >= 3 the result is "never to overlap <= 1", not "never lowers".
Result: Theorem A (Delta(row) = product of Delta(block)), Theorem B (pair block => never almost separate; contains E-412's Theorem 2 at every margin), Theorem C (almost separate row with a relation of length >= 3 never has b = c = 0).
Power: control rows where lowering is true are "not excluded"; planted error caught 1 068/1 068; 3 misses of 2 699 NOs at n = 10 against E-412's finer invariant.
Consequence: H-010 stays SUPPORTED; bystander cells at all margins closed for pairs; the m >= 3 intermediate lowering and J != 0 remain.
Reproduce: see `workshop/rounds/167/maverick.md` *Reproduction*.

## E-420 — Twisted Hochschild product ranks HH(S^-a) x HH(S^-b) and the Z/m rotation agree on the 6, 6, 2 components of the n = 12 14-class, but have no power beyond E-409's dimensions (0 of 21 Cartan-level, 0 of 20 F-055 known-NO pairs tied on h are separated); rotation character is fixed by the Coxeter key (supertrace formula; 0 failures in 6 132 traces on 438 LNAs, n = 5..10)
*2026-12-29* · **`workshop/rounds/167/experimentalist.md` (`experimentalist_*.py`)** · *workshop round 167, experimentalist, refereed by toolsmith (minor revision, all three required items done)*

Scope: LNAs, F_30661 (three members also F_4201); products a + b <= 8 on the 47-group, rotation m <= 5 (m = 6 one member per component). Not covered: S^a with a > 0 (mixed products), brackets, Massey products, larger a + b or m.
Result: all products with nonzero target are rank 0 in the 14- and 33-class; positive control 5504030 (3,4)x(3,4) rank 1. Agreement of the components is not evidence of derived equivalence. H-032 stays OPEN, lower bound 3. Recommendation: stop this line.
Power: none beyond the dimensions (see entry text); says NO only where dimensions already differ.
Reproduce: see `workshop/rounds/167/experimentalist.md` *Reproduction*.

## E-419 — Theorem N: at N_15(3), N_15(8), N_14(4), N_14(6) every pair-case cone with p1 a multiple of a full period has bounded nu-orbit and returns, for every X (F_P, F_1000003, F_32003, not Q); half periods open for indecomposable X; N_16(7) has no codim-2 graded CI model (given (G), (W))
*2026-12-29* · **`workshop/rounds/167/theorist.md` (`theorist_*.py`)** · *workshop round 167, theorist, refereed by skeptic (minor revision; response did all three items; the a > 0 field argument at N_16(7) is new and not refereed)*

Scope: hypothesis of Theorem N checked at seven LNAs (the four, N_14(5), N_14(7), N_16(7)); N_17(6) over F_32003 only. Half periods p1 = 8, 6: all uniserials of the four, F_P. (H) restated for X *indecomposable*: false for X = S1 + S3 at N_14(6), p' = 6; referee found 0 failures in 1 651 indecomposable cases.
Result: Theorem N / Corollary N' proved (V_j-argument); without the K0 condition half-period return is false (10 uniserials); no model with a < 0 at N_16(7) over any field, a > 0 over Q, F_P, F_1000003, F_32003.
Power: `--plant=free` says YES (14/14, 15/15): the return test does not see naturality, which rests on the obstruction o and HH dimensions. Wrong pairs/zero maps refused.
Consequence: the bounded-orbit step of H-033 is proved at full-period multiples; one open step (H). Lemma U at non-CI LNAs still unproved; F-061 stands.
Reproduce: see `workshop/rounds/167/theorist.md` *Reproduction*.

---

## E-418 — Theorem T's hypothesis on a second nu code at N_15(3), N_15(8), N_14(4), N_14(6); step (R) of E-415 is FALSE as stated (3033030, 56055044030); Lemma B (finite field: periodic iff bounded orbit), Lemma D', Proposition S (conditional on (G), (W)); (R') narrowed away; F_P, F_1000003 and F_32003
*2026-12-28* · **`workshop/rounds/166/theorist.md` (`theorist_twist2.py`, `theorist_rno.py`, `theorist_rtest.py`, `theorist_mult.py`)** · *workshop round 166, theorist, refereed by skeptic (major revision on (R'); the items below were confirmed by the referee and are all that is promoted)*

Scope: second code (maverick's nu, r163 Hom/cone code): four LNAs, one E each, F_P (P = 2^31-1) and F_1000003, not Q. (R) counterexamples exact (Lemma O, E-393). Lemmas B, D' over finite fields; Proposition S conditional on (G) and (W) of E-364 and a codim-2 graded CI model.
Result: nu^p1 T_E(P_i) ~ P_i[q1] at all projectives of the four, 15/15, 15/15, 14/14, 14/14 on both primes; so Theorem T's hypothesis rests on two codes. (R) of E-415 fails: at 3033030 (n = 9, X = S1) the cone C is exceptional with [nu^8 C] = [C] but has Hom^* to two slopes, so never returns; same at 56055044030 (n = 13). The proposed repair (R') (p1, p2 both in {half periods of maximal cyclotomic indices, doubles}) is REFUTED by the referee at 250404400 (n = 11, X = [2,4], T = nu^6[-7]: [nu^4 C[-5]] = [C], C first returns at nu^8; 166 such maps of index (8,12) were counted as successes by the author's script); the weaker "C returns at some p2 in per" has no failure in the referee's runs (n = 11..13, 1 092 + 1 991 + 1 447 + 771 maps). Still unproved: the nu-orbit of the cone is bounded (equivalent to returning over a finite field). N_16(7)'s reversed direction is reduced to the sign of a in (a)[e] given a CI model, none known.
Power: planted maps refused (zero map 0/15, 4/15, 0/14, 0/14); wrong pairs 0/15, 0/14; (R) NO cases confirmed by Lemma O.
Consequence: E-415's (R) is withdrawn; H-033 / Lemma U at non-CI LNAs not proved; F-061 stands.
Reproduce: theorist.md *Reproduction*; `.venv/bin/python workshop/rounds/166/theorist_twist2.py` (seconds to a minute).

## E-417 — Theorem T's check at N_15(3), N_15(8), N_14(4), N_14(6): refuses 111 of 111 wrong evaluation maps (K0 sees none), every wrong object set and wrong power tried; but says YES at 355 algebras named by one- or two-digit misspellings, so the string guard carries the identity; guard refuses 18 832 of 18 832; F_32003 (maps also Q)
*2026-12-28* · **`workshop/rounds/166/skeptic.md` (`skeptic_twist.py`, `skeptic_guard.py`, `skeptic_k0T.py`)** · *workshop round 166, skeptic, refereed by experimentalist (accept)*

Scope: the four algebras, the author's `theorist_twist.py` code (one nu code for the check itself), E uniserial. 124 zero patterns: NO at 111, YES at 13 (P_i is a shift of some E_j, so the map is right: Krull-Schmidt rule predicts all 875 runs). 226 other uniserials fail; 0 of 1 760 power cells differ from prediction. Misspellings: 42/178 one-digit and 336/3 624 two-digit pass (355 algebras); a string-comparison guard refuses all 18 832. Referee found no counterexample to "K0 passes implies YES" in 1 794 further algebras (n = 7..10, three-digit samples).
Power: this is the power test (truth known by Krull-Schmidt and the r159 returns). Limit: after K0 the full check never said NO on a wrong algebra.
Consequence: any run of Theorem T's check must use the string guard (`skeptic_guard.py`); the check alone does not identify the algebra. F-061 stands.
Reproduce: `.venv/bin/python workshop/rounds/166/skeptic_twist.py maps` (about 1 min); `.venv/bin/python workshop/rounds/166/skeptic_guard.py`.

## E-416 — Literature: Lemma O is Burban-Kalck 1103.3936v3 Lemma 5.3 (variant Gnedin 2502.14852v1 Lemma 1.4); Lemma D's open-orbit step is Huisgen-Zimmermann-Saorin math/0012119v1 Cor. 8, 9 (k algebraically closed; descent partly our own remark, Zimmermann 1112.3458v2 Cor. 8); finite-field periodicity is an application of Al-Nofayee-Rickard 1311.0504v1 proof of Thm 2.1; the bounded offset of Lemma U at the six non-CI LNAs needs neither
*2026-12-28* · **`workshop/rounds/166/scholar.md` (`scholar_terms.py`)** · *workshop round 166, scholar, refereed by theorist (minor revision, all three required items done)*

Scope: five arXiv papers read in PDF, theorem numbers matched in text; "needs neither" is a reading of the written proofs of rounds 155-165 for the nine LNAs of F-061. Jensen-Su-Zimmermann "Degenerations for derived categories" not found (UNVERIFIED). Growth table (four LNAs, F_32003) is forced by finiteness of the field, not by rigidity.
Result: E-393's "folklore" is replaced by the citation; Lemma D in E-415 is no longer UNVERIFIED over algebraically closed fields (Cor. 9 printed without proof; two-line argument given). Lemma O enters only at "no third slope" and the direction lemma; D only at uniqueness of direction.
Power: n/a (literature).
Reproduce: `.venv/bin/python workshop/rounds/166/scholar_terms.py` (seconds).

## E-415 — Why the Theorem C certificate exists, round 165: at N_15(3), N_15(8), N_14(4), N_14(6) nu^p1[-q1] is the inverse twist along an exceptional cycle, so the certificate is a natural triangle (Theorem T); direction unique for a given T and s2 (Lemma D, one citation unverified); Theorem C' (towers); existence elsewhere NOT explained; scan n = 10..13 over F_32003
*2026-12-27* · **`workshop/rounds/165/theorist.md` (`theorist_twist.py`, `theorist_twistp.py`, `theorist_scan.py`, `theorist_cover.py`)** · *workshop round 165, theorist, refereed by skeptic (minor revision, required items done; second nu code for Theorem T and a source for Lemma D's open-orbit step not done)*

Scope: Theorem T / Lemma D / Theorem C' are proofs for A of finite global dimension (T: line-quiver quotient); the finite check of T's hypothesis is over Q and F_32003, one nu code, at four LNAs (N_14(4), N_14(6) are not in F-061). Scan of LNAs with Coxeter matrix of finite order, F_32003, p1, p2 in {K0 period, twice it}, random maps: two maximal cyclotomic indices 1 341 of 1 343 certify, all in direction ->S (n = 12, 13 sampled: 323 + 364 algebras in full); three indices: 0 of 12 certify. NOT covered: Phi of infinite order (most LNAs), one direction for all T, (R) below, N_16(7)'s reversed direction.
Result: the certificate is a natural triangle T X -> X -> C_X at those four LNAs. Existence of a returning cone elsewhere reduces to (R) only in the pair case (658 of 1 061 simples at n = 11; 4 of the 7 F-061 algebras Theorem T misses); outside it, open. The first submission's title overclaimed ("one unproved step"); the referee's correction stands.
Power: three maximal indices fail 12/12 where Theorem C part 3 forbids a certificate; wrong pair (8,9) 0/15 at N_15(8), (6,7) 0/14 at N_14(5), over Q and F_32003.
Consequence: F-061 stands; Lemma U at non-CI LNAs is still not proved. Lemma D rests on an open-orbit statement quoted from memory (UNVERIFIED).
Reproduce: theorist.md *Reproduction* (seconds to 1 min per command; `theorist_all.sh` about 55 min, not run end to end).

---

## E-414 — Hom(S_i, nu^p S_i[-q]) at the 99 non-returning simples of the nine F-061 LNAs, round 165: zero at 50 of the 66 at the six non-CI LNAs; the out form survives only at N_16(7); a direction lemma makes the certificate's direction unique (all 99); E-410's two failing orders close with the doubled pair (F_P and others; one nu code over Q for the lemma)
*2026-12-27* · **`workshop/rounds/165/toolsmith.md` (`toolsmith_hom.py`, `toolsmith_direction.py`)** · *workshop round 165, toolsmith, refereed by theorist (minor revision, all 3 required items done)*

Scope: simples S_i -> nu^p S_i[-q], the two recorded pairs of each LNA, all shifts, over Q and F_P (P = 2^31 - 1); multiples j <= 4; direction lemma for every multiple. Not covered: maps between different simples, other LNAs, why Hom vanishes, why N_16(7) is reversed. Doubled-pair certificates: F_P, F_32003, F_1000003 with first nu code, and Q/F_32003 with the second, at non-returning simples.
Result: out is 0 for both pairs at 50 of 66 (six non-CI LNAs); at 6 of the other 16 a map exists but cannot work (direction lemma, using Lemma O, E-393; S6 of 0033440400 an exact NO); of 396 cells 179 certify, 211 fail by Hom = 0, 6 by the lemma. E-410's failures at N_15(8) (5/15) and N_17(6) (8/17) were a too-short period: doubled pairs close 15/15 and 17/17. At N_15(3) the half period does work ((9,10), cone (8,9), 15/15; the recorded pairs there are not minimal).
Power: forced zeros 220/220 (different-slope returning simples), forced dim 1 at 29 returning simples; planted nu := id, wrong power, cancelling pair, q + 2 all caught 9/9; planted zero map certifies 0 of 99.
Consequence: F-061 not weakened (Theorem C allows both directions; every simple certifies in one).
Reproduce: toolsmith.md *Reproduction* (3 s to 6 min per command).

---

## E-413 — NO-power of the Theorem C certificate, round 165: 24 of 24 wrong-slope plants refused at the six non-CI LNAs (invisible to K0; slope test, not map test); YES at all 30 E-411 misspellings (correct: the certificate does not identify a string); nine strings pass a non-author audit; F_32003 only
*2026-12-27* · **`workshop/rounds/165/skeptic.md` (`skeptic_plant.py`, `skeptic_no.py`, `skeptic_audit.py`, `skeptic_resp.py`)** · *workshop round 165, skeptic, refereed by experimentalist (minor revision, all 3 required items done)*

Scope: F_32003, second nu code (`rounds/163/theorist_sk.py`); the nine, the 30 passing one-digit neighbours, 5 two-slope LNAs at n = 11, `777777777000000`; plants q +- 2 only (also (kp, kq +- 2), k = 2, 3: 48/48 NO, referee). Not covered: other fields at the new algebras, any natural algebra where K0 passes and the certificate fails (none found).
Result: the certificate says NO at every wrong-slope plant (K0 passes all), but refuses by the terms of nu^p C (differ at >= 8 simples in each of 96 runs), so this is power against a wrong slope, not a wrong map; map controls: zero map at the six and `257500400` in order (8,10), (6,7). At the 30 misspellings it says YES 30/30 (also at p = 1000003), no third slope. NO at K0-NO algebras is forced by K0 (code test only). String guard: the nine pass; (n, chi, number of uniserials) alone lets 22 of 8 945 two-digit neighbours through, return counts catch those but not the opposite algebras of three LNAs: compare the strings.
Power: see Result. Consequence: F-061's "wrong-slope plant at a non-CI LNA" is now done; H-033 stays OPEN.
Reproduce: skeptic.md *Reproduction* (13 s to 10 min per command).

---

## E-412 — H-010 for tilting mutations, round 163: the Cartan form with the two end projectives marked is preserved by interior tilting sequences; proves (3,3), (3,4) at start-gap 1 and (4,3) at gap 2 never become almost separate (any length, any margin; J = 0 at each step); computed NO for the 8 capped E-343 cells (margins 1-3), clean (4,3) cells n <= 14, isolated pairs n <= 11
*2026-12-25* · **`workshop/rounds/163/maverick.md` (`maverick_marked.py`, `maverick_link.py`, `maverick_response.py`)** · *workshop round 163, maverick, refereed by theorist (minor revision, all 3 required items done)*

Scope: tilting mutations only (J = 0 at each step); NOT covered: bystander cells at all margins, (l,l) with l >= 4 lowered to an intermediate overlap, sequences that mutate an end. The gate-only harness also admits J != 0 steps: at n = 8, K = 4, 24 such steps from 4 of 429 rows; none on the 9 capped cells at K = 3 (K = 4 not run, K = 3 takes 7 min 42 s).
Result: Lemma 1 (marked Euler form preserved; padding at source/sink preserves derived equivalence) and Theorem 2 (the gap-2 argument asked for by the round-168 deadline; referee checked step 4 closes at every length via chi - chi_A = (a - a_A)(1 - x^(2+p+q))). Also: E-336's NO at k = 4 for (8,5)(10,4)+(14,2) was a depth artefact: it lowers 3 -> 2 at k = 5.
Power: the invariant says NO where NO is true (all 744 end-moving links at n = 7 change it; 0 of 25, 111, 513 interior links at n = 5, 6, 7) and does not say NO on the three lowering controls.
Consequence: H-010 stays SUPPORTED and is not retired; the 168 shards (E-388) need not be run for tilting mutations. Not proved: all pairs, all margins.
Reproduce: see maverick.md *Reproduction* (each command seconds to 4 min).

---

## E-411 — Independent rebuild of E-408's K0 two-factor test (no Cartan matrix): 84/84 simples at the six two-family LNAs and all 40 rows reproduce; planted NO refused 38/38; but the 84 are six identities decided by chi, and 30 of 275 one-digit misspellings of the six also pass (5 at N_17(6) share its whole uniserial return table)
*2026-12-25* · **`workshop/rounds/163/skeptic.md` (`skeptic_k0res.py`, `skeptic_k0cmp.py`, `skeptic_resp.py`)** · *workshop round 163, skeptic, refereed by experimentalist (minor revision, all 3 items done)*

Scope: K0, exact integers; the six LNAs; neighbours up to two digits (6 028: 108 pass, exactly those with the same chi); Phi orders up to sign 63, 84, 72, 45, 35, 45. No Hom or cone computed.
Result: E-408 confirmed. The 18 one-factor kills are real returns with exact q (nu code in the stable category). With Phi of finite order, F'F = 0 is one identity per algebra, decided by the cyclotomic indices of chi: the count is 6 facts, not 84.
Power: NO on 38/38 wrong pairs, on 5 algebras where no pair works, at N_16(8); 2 planted code errors caught 6/6. No power against a wrong algebra with the same chi.
Consequence: a K0 pass or a recorded return table does not identify the algebra: check the string (E-406's mistyped strings).
Reproduce: `.venv/bin/python workshop/rounds/163/skeptic_k0res.py six` (0.1 s); `controls`; `unique`; `neighbours`; `skeptic_k0cmp.py rows|ret|chi`.

---

## E-410 — Lemma U's bounded offset by a finite certificate (Theorem C, any A of finite global dimension): holds at N_14(5), N_15(3), N_15(8) and the six non-CI LNAs, every simple, over Q and F_P; no third nu-periodic slope at those; no graded Gorenstein R with R_0 = k and Serre functor (1)[1] at N_16(7), N_17(6)
*2026-12-25* · **`workshop/rounds/163/theorist.md` (`theorist_cert.py`, `theorist_check.py`, `theorist_noci.py`, `theorist_sk.py`)** · *workshop round 163, theorist, refereed by skeptic (minor revision, all 3 items done; referee's independent nu code reproduces every count and, over Q, all nine)*

Scope: a map per simple (f_S: nu^{p1} S[-q1] -> S or reverse) whose cone has the other slope; hypothesis checked by machine at 9 LNAs only (N_14(5): c_lo = -19/5, c_hi = 14/3; N_15(3): -71/9, 80/9); fields Q, F_P (2^31-1), F_32003 (some also F_2, F_3, F_1000003). NOT covered: other LNAs; E-375's exact increments (unproved); number of orbits per slope; naturality of the maps (R(A)). Two nu codes agree.
Result: the bounded-offset form of the end law (upper half for every object; lower half only for objects with Hom^* != 0 to both slopes, Lemma W) follows without R(A), (G) or LMR Conj 5.7. Operator-ring route is NOT closed in general: only the quoted-(G) Corollary N at Serre functor (1)[1].
Power: NO at N_16(8) (0/16), and wrong pairs/planted zero map at N_14(5) give 2/14; Corollary N says "not excluded" where a CI model is known.
Consequence: H-033's Lemma U at non-CI LNAs is proved at the six at the scope above; H-033 stays OPEN (E-375 increments, orbit count, D vs S').
Reproduce: `timeout 10m bash workshop/rounds/163/theorist_all.sh` (~8 min); `theorist_sk.py [--Q]` (26 s / 13 s).

---

## E-409 — Twisted Hochschild dimensions h(k,i) = dim HH^i(A, nu^k) on LNAs (n = 5..12, windows |k| <= 6..9): NO-capable (split 10 key groups at n = 10..12, incl. the 14 + 33 split of the group of 47) but every split is already visible at the Cartan level; the three 14-class components agree for k = -8..9; 0 of 19 F-055 pairs separated (k = -6..7)
*2026-12-24* · **`workshop/rounds/162/experimentalist.md` (`experimentalist_twhh.py`, `experimentalist_cross.py`)** · *workshop round 162, experimentalist, refereed by skeptic (minor revision, the one required item done)*

Scope: dimensions only over F_32003 (group of 47 also F_2); n = 5..9 k = -5..6, n = 10 k = -4..5, n = 11, 12 k = -3..4; 14-class k = -8..9; F-055 pairs k = -6..7. Cartan-profile agreement checked on every member of the 8 groups by the referee (signature, SNF(S)).
Result: h splits no key group at n <= 9 (one real NO case there, F-010: missed); the guess 'one degree on trees' is false (D5~ at k = -2), a wild-trees-only version holds on 115 quipus and is a guess.
Power: NO fires at the group of 47 (k = -3) and n = 10 (k = -2); MISS on all 19 F-055 pairs; planted resolution errors 6/6 caught; referee's independent bar-complex agrees 408/408.
Consequence: H-032's 14-class is not decided by twisted dimensions; stop this count (experimentalist's recommendation, adopted). Library untouched.
Reproduce: see experimentalist.md *Reproduction*.

---

## E-408 — K0 test of the certificate form of Lemma U at the six two-family LNAs with no known CI model: the two-factor condition (F'F = 0 with F = (-1)^q N^p - 1) holds for 84/84 simples; one factor alone kills only the 18 recorded nu-periodic simples; the recorded (p, q) pair is the unique minimal pair with p <= 40; necessary condition only
*2026-12-24* · **`workshop/rounds/162/toolsmith.md` (`toolsmith_k0cert.py`)** · *workshop round 162, toolsmith, refereed by theorist (minor revision, all 3 items done)*

Scope: K0 only, exact integers; six LNAs + 5 CI controls; scan of all LNAs n = 7..11 for whether any pair passes: some pair at 11/77/415/234/2129, none at 0/0/0/0/5 (n = 7..11). No Hom space or cone computed. Sees only the parity of q.
Power: NO (exit 1) at N_16(8) and 30302; 12/12 planted parity errors, 12/12 single-family plants, 2/2 half-period plants caught. No LNA with finite-order Phi where NO-pair works.
Correction to E-406: the growth rows labelled N_16(7) and N_17(6) were run on other algebras (`66666666666000` = N_16(6) at K0; `777777777000000`). On the correct strings `77777777700000`, `666666666660000`, exponents at k = 64 are 0.90 and 0.96 (range 0.71-1.02); 'looks linear to k ~ 125' survives; the Phi-orders 156 and 280 in `scholar_k0.out` also belonged to the wrong strings (indices give 84 and 72).
Consequence: H-033 stays OPEN; the certificate form is not obstructed at K0 at the six.
Reproduce: `.venv/bin/python workshop/rounds/162/toolsmith_k0cert.py six` (7 s); `controls`; `scan`.

---

## E-407 — Literature, round 162: derived invariance of HH^i(A, nu^k) for all k is a theorem (Belmans-Fu-Krug arXiv:2309.06244v2 Thm A.4); k = -1 dimensions split no LNA key group at n <= 9 (one real trial, F-010); the bounded offset of Lemma U is not in EL, KOT, Fan-Filip, Fan-Fu-Ouchi, Han, Chang-Elagin-Schroll; each half is equivalent to an aisle stable (hi) / co-stable (lo) under nu^p[-q], a restatement not a reduction; none of 529 LNA hearts of the 0044055000 key group (a <= 10) is such an aisle; Happel's own Serre-functor number still UNVERIFIED (D^b(mod A) ~ stmod A^ is II.4.9 at second hand)
*2026-12-24* · **`workshop/rounds/162/scholar.md` (`scholar_enclose.py`, `scholar_heart.py`, `scholar_plane.py`, `scholar_response.py`)** · *workshop round 162, scholar, refereed by maverick (minor revision, all 4 items done)*

Scope: 15 e-prints read in part; enclosures (Lemma E: subadditivity bounds uSdim <= -m(k)/k at every single k) at the six LNAs to k <= 130 (one of six re-run by referee); hearts a <= 10 only (null has no power against the bounded offset: fires only on D_4). Best lo offset -1 at 11 LNAs.
Erratum (for RETRACTIONS.md l. 36 / R-017): F-010 is split by q_S, not SNF(S); confirmed on all 36 F-010 LNAs (SNF constant, q_S splits 18 + 18).
Consequence: H-033 stays OPEN; Serre-dimension literature gives only the free half (E-393 Lemma W).
Reproduce: see scholar.md *Reproduction*.

---

## E-406 — Literature (round 161): (G) has a numbered bigraded source for standard-graded CI (arXiv:1905.02375v2 Thm 2.5, Prop 2.7; weighted case by the scholar's one-line bridge, not a citation); for all modules over a non-CI ring it is contradicted (1003.5398v1 Rem 6.8); at the six LNAs with no known CI model nu-growth looks linear to k = 123-130 (observation, one prime, one nu code); Lemma B (graded Gorenstein model with R_k = O(k^p) is a CI of codim <= p + 1, scholar's own, refereed); stmod Serre functor = 1702.01866v3 Prop 2.17; F1, F2 and the D^b(mod) form of Keller 3.12 follow from 1310.3479v3 and 2012.11927v4
*2026-12-23* · **`workshop/rounds/161/scholar.md` (`scholar_growth.py`, `scholar_k0.py`)** · *workshop round 161, scholar, refereed by toolsmith (minor revision, all 4 items done)*

Scope: nine e-prints read in part (new files in `research/literature/`: 1310.3479, 1702.01866, 1905.02375); classical originals (Gulliksen, Eisenbud, Avramov-Buchweitz, Happel, Rickard) NOT read, Happel's own statement number stays UNVERIFIED. Growth: 15 LNAs, simples only, k <= 123-130 for the 11 two-family LNAs of n = 12-17 (three long runs are the referee's), N_16(8) to k = 48.
Result: see scholar.md table. "Non-CI" in E-399 means "no known CI model"; Lemma B says that if one of the six has a graded model with polynomially growing R_k it is a CI of codimension exactly 2, so the operator-ring route is not excluded there. Prior record narrowed: R_k and linear growth at n = 10-12 are in E-245, E-246, E-251, E-253, E-346, E-375.
Power: (b) could be contradicted and is, for non-CI; growth control rows (30302, N_16(8)) are forced by K0, so they test the code, not Lemma B.
Consequence: H-033 stays OPEN; E-399's (G) now has a source for standard grading; F1, F2 citation debts of H-034 are discharged by 1310.3479v3 / 2012.11927v4 (unnumbered text; numbers in the scholar's table).
Reproduce: see scholar.md *Reproduction* (`.venv/bin/python workshop/rounds/161/scholar_growth.py 0044055000 130 90`, `scholar_k0.py`).

---

## E-405 — Non-author, module-theoretic End(T) certificate (no complexes, no Lemma H, no Groebner step): YES at 2 000 random gate-admitted F steps (n = 10, 11, 1 000 each, depth <= 4, seed `skeptic161`, none with an arrow parallel to another path) and at E-392's 129 listed ambiguous depth-4 steps (J = 0); NO on 9 297/9 297 truth-NO planted children, 879/879 truth-NO degenerations, 7/7 known J = 1 steps
*2026-12-23* · **`workshop/rounds/161/skeptic.md` (`skeptic_endmod.py`)** · *workshop round 161, skeptic, refereed by theorist (minor revision, all 3 items done)*

Scope: n = 10, 11; F side; default gate; acyclic parents and children; depth <= 4; sample uniform on random walks. 0 of 2 000 sampled children is ambiguous; that class is covered only by E-392's 129 listed and E-390's 22 hits (selected, not random). Not covered: R steps, cyclic parents or children, depth >= 5, n >= 12, the rest of E-392's 236 292 steps. Over Q. 0 failures in 2 000: 95 % bound about 0.15 % for this walk distribution, no information on ambiguous children. Shared inputs: parent, child and `_Arrows` key order.
Power: legs J, MOR, REL, SURJ, DIM live; EXT never fires. 1 551 of 2 000 classified independently by the referee, 129/129 YES re-run (33 s), full 16-shard rerun matches except CPU time.
Consequence: F-060's thin leg (non-author End(T) certificate at 37 steps) now has 2 000 + 129 + 37 steps; H-023 status unchanged (SUPPORTED at scope).
Reproduce: see skeptic.md *Reproduction* (`skeptic_endmod.py controls | hits | listed | sample N LO HI --plants`).

---

## E-404 — H-023 step 4, 'other' children: the 19 210 'other' children are a class of E-385's rigidity screen, not of Step 4 (no lemma mentions diamonds or slot sizes), and each carries at least one End(T) certificate (E-385, E-389); Theorem S (relative to a reading of `procedure.py`): over Q, whenever no oriented cycle meets D(i), the pre-`reduce` output of `mutateAtVertex` is End(T), without gate, J = 0, minimality or Fosse 3.1; false over F_2
*2026-12-23* · **`workshop/rounds/161/theorist.md` (`theorist_step4.py`, `theorist_fp.py`)** · *workshop round 161, theorist, refereed by skeptic (minor revision, both items done)*

Scope: proof for k = Q (or char 0 with rational relations), uniform relations of length >= 2, vertex i with an out-arrow and no oriented cycle in D(i); relative to a code reading, not a verification; R steps by op-duality only. Machine check over Q: random parents 4-6 vertices, seeds 1, 2, F side: 6 834 YES, 0 NO, 8 SKIP; `reduce` raised at 17 of 618 cyclic parents. Characteristic p: F_2 counterexample at a gate-admitted step (step 7's kernel is taken over Q); variants at p = 2, 3, 5, 7 (`theorist_fp.py`).
Power: E-211 (cyclic D(i)) NO, YES after adding the missing relation; dropped-relation plants 5 291 NO (dimension only; no dimension-keeping plant); a harness error caught.
Consequence: 'other' unchecked is wrong, 'unclassified for rigidity' is right; F-059/F-060 wording and H-034 shrink (below). Over F_p the library's step 7 is wrong at a gate-admitted step: a library/docstring consequence, thread opened on the board.
Reproduce: `.venv/bin/python -W ignore workshop/rounds/161/theorist_step4.py controls`; `.../theorist_step4.py random 1000 1 acyclic --reduce`; `.../theorist_fp.py`.

---

## E-403 — T10 / H-032 / F-055: T10 closable (the 33-class depth-7 run with `refuseNonTilting` on is decided in advance; one more 33-class ball, n = 12, depth 7, 3040400030, refusal inert); 15 of the 28 depth-8 14-class balls (n = 12, flag on, each under 10 min) find no join, H-032's lower bound stays 3 components; F-055's reproduce scripts run without cypari, row for row identical
*2026-12-19* · **`workshop/rounds/159/toolsmith.md` (`toolsmith_d7probe.py`, `toolsmith_d8part.py`, `toolsmith_nopari.py`)** · *workshop round 159, toolsmith, refereed by experimentalist (minor revision, all 4 items done)*

Scope: T10: E-376's recorded data plus ONE 33-class ball (3040400030, root and dual, depth 7, F only, defaults), flag on and off; the other 65 33-class balls not run. H-032: 15 of 28 14-class balls at depth 8 (112-546 s each), compared with re-run depth-7 balls of the other 13 (identical to round 147's records); the 13 largest depth-8 balls (about 11 000 CPU-s, including both balls of the 2-member component) not run (OVERNIGHT, not approved). F-055: all 7 + 13 rows of `skeptic_qsno*.out` and plant3 seed 1 only, through a pure-Python stand-in for six PARI calls; the stand-in's NO verdicts are not tested by its planted errors (14/14 planted rows stay NO), its power rests on nvec matching in 20 rows and the YES controls.
Result: with the flag on every step taken has J = 0 hence is tilting, so "0 cross joins" is forced (chain uses Keller 3.12 D^b form, UNVERIFIED F1, F2); the 33-class is already one component at depth 6 (E-376). On 3040400030 the on and off balls are identical key for key (8 695 / 9 603 nodes, 0 cross). Depth-8 partial: 146 022 keyed nodes, 0 cross, 627 refusals, same LNA hits as depth 7; `comp` gives (6, 6, 2) again, no join. This sub-walk can find a join, not exclude one.
Consequence: F-057's "cost on non-thin balls untested" is stale (E-376). H-032 unchanged (OPEN, lower bound 3). T10 goes to conference 160's ledger as closable.
Reproduce: `.venv/bin/python workshop/rounds/159/toolsmith_nopari.py workshop/rounds/110/skeptic_qsno.py` style as in the submission's Reproduction; `workshop/rounds/159/toolsmith_d8part.py` (one ball per command, `timeout 10m`).

---

## E-402 — F-056 re-derived non-author without its secondary input: at n = 5, 6, 7 every step of the shortest B_n -> A_n paths (8, 11, 14 steps) is mu^+_U or mu^-_U by an explicit exchange triangle (cone of a minimal approximation ~ y or y[1]), so silting by Aihara-Iyama Def 2.30 + Thm 2.31 alone; E-328's use of AI Prop 2.36 on a merely presilting T' was an unstated step
*2026-12-19* · **`workshop/rounds/159/theorist.md` (`theorist_mutcheck.py`, `theorist_unique.py`, `theorist_cartan.py`)** · *workshop round 159, theorist, refereed by skeptic (minor revision, all 3 items done)*

Scope: n = 5, 6, 7; shortest paths rebuilt by own BFS (4, 5, 6 paths; 8, 11, 14 distinct steps = E-328's counts); exact arithmetic over Q; the round-107 chain-map, cone and minimisation routines are shared with E-287 (not an independent code, and a consistent error in both is not excluded); nothing for n >= 8 or for "shortest" itself.
Result: triangle test refuses 6/6 planted composites, 33/33 wrong-direction steps; iso(C, z) passes for exactly the target among 300 / 450 / 630 candidates at every step (referee's check, re-run); the y -> y[2] plant is decided by Hom vanishing, not by the cone code. Cartan matrix of A_n is zero exactly on the strict upper triangle and at (n, 1) (n = 5, 6, 7).
Consequence: F-056's chain claim no longer needs D^b(B_n) ~ D^b(kD_n) or completeness of the object list; the record's E-328 step (AI Prop 2.36 printed for silting N, applied to presilting T') was unstated and is repaired by this route. F-056's remaining dependence (exceptional-object counts, "shortest") is unchanged.
Reproduce: `.venv/bin/python workshop/rounds/159/theorist_mutcheck.py 5` (and 6, 7); `theorist_unique.py`.

---

## E-401 — F-058 replicated with a third nu code (Happel embedding into stmod of the repetitive algebra, no complexes): at n = 14-15 on all uniserials, over GF(2), GF(3), GF(1000003), GF(2^31-1) (no char 0), kA_15/rad^3, kA_15/rad^8, kA_14/rad^5, N_14(4), N_14(6) return with exactly two slopes (not FCY), 3 FCY controls one slope; returns are module isomorphisms in stmod(A^)
*2026-12-19* · **`workshop/rounds/159/skeptic.md` (`skeptic_nu3.py`, `skeptic_cmp.py`, `skeptic_prereg.txt`)** · *workshop round 159, skeptic, refereed by theorist (minor revision, all required items done; citation item partly)*

Scope: five n = 14-15 algebras plus controls N_15(2), N_14(2), N_14(3); uniserial objects only; returns with c + d <= 320; the three n = 10-11 one-shift groups compared at GF(1000003) only and stay undecided; no char 0 run; relies on Happel's embedding and Serre(stmod A^) = Omega o nu (statement number owed: Happel 1988 Ch. II, Thm II.4.9 cited from memory, UNVERIFIED).
Result: pre-registered slope sets (10/9, 9/8; 7/6, 6/5; 7/6, 13/11) all hit; controls 7/8, 13/15, 13/12; on 8 algebras 81/81 returning objects and first returns equal the recorded termwise-nu code's. Planted errors caught except one that is a basis change; the built-in "nu P_i = I_i" check is only a consistency check on structure constants, not a direction test.
Consequence: F-058 rests on three codes; E-353's caveat that uniserial returns matched dimension vectors only is closed for N_14(4), N_14(6). Not narrowed: char 0, non-uniserial objects. Four primes already existed in F-058/E-355.
Reproduce: `timeout 10m .venv/bin/python workshop/rounds/159/skeptic_nu3.py` (see the submission's Reproduction).

---

## E-395 — H-023 Step 4 / T5: non-author replication of the library child = End(T) isomorphism at 37 distinct steps (22 depth-4 hit steps of E-390/E-392, n = 10, 11, and F-059's 16 n = 11 rows): exact certificate from the skeptic's own code, YES on all; 201 degenerations NO, planted bugs caught; E-306 78/78 retired unreproduced
*2026-12-17* · **`workshop/rounds/157/skeptic.md` (`skeptic_iso.py`, `skeptic_binctl.py`)** · *workshop round 157, skeptic, refereed by experimentalist (minor revision, all 3 items done)*

Scope: 37 distinct steps (a4 is both the calibration hit and E-357 row a4), F side, acyclic parents; library children and the parent's relations are shared inputs. Not covered: any other depth-4 step, J at depth 4, cyclic children, R steps, depth >= 5, n >= 12.
Result: End(T) built from the skeptic's own K^b table code (not Lemma H); arrow map searched, exact check of relations, span mod rad^2 and dimension. YES on all 22 hit steps and the 16 rows. Controls: 201 flat degenerations (34 same-profile) NO 201/201; planted bug "skip span" flips 90 to YES (caught); 380 automorphism-relabelled children YES 380/380; the binomial-dropping bug is not caught by the degeneration plants but is caught at verifier level by perturbed-point plants (188/188 rejected by the real verifier, accepted by the bug; the referee's 113/113 reproduced). The E-357 rows had truth-YES plants only; NO-power there is borrowed from the 22-step controls. Side result: all 62 degenerations of the skeptic's generator with the child's derivation dimension are isomorphic to the child (E-392 had left these open). E-306's 78/78: retired (nothing in the record cites it, it tests only the meet iso, its pickle is gone).
Consequence: F-059 loses its "iso check is author-only" caveat at its scope and the 22 depth-4 hits; it is neither widened nor narrowed.
Reproduce: `timeout 10m .venv/bin/python workshop/rounds/157/skeptic_iso.py` (see the submission's Reproduction for the five modes).

---

## E-396 — H-023 / T5, T10: J = 0 and the Lemma-H-only certificate say YES at all 236 292 depth-<=4 F steps of E-392 (n = 10, 11) and E-390's 12 hits (0 J != 0, 0 NO); the same at 51 338 key-kept n = 12 depth-4 steps (key group of 47) and 31 118 depth-5 steps of its 14-class; 7/7 known J = 1 steps give NO
*2026-12-17* · **`workshop/rounds/157/toolsmith.md` (`toolsmith_d4j*.py`)** · *workshop round 157, toolsmith, refereed by skeptic (minor revision, 3 items done by wording)*

Scope: E-392's exact balls (400 random n = 10, 200 random n = 11 LNAs, seed 155) plus E-390's 12 hits; n = 12 key group of 47 only (library search, key guard on, `refuseNonTilting` off), depth 4 (94 balls) and depth 5 for the 14-class; acyclic parents (S_k = 0 holds trivially there and is not tested). J engines: two toolsmith implementations (`fosse`, `isTiltingAtVertex`, the latter added in round 125, E-323) that apply the same criterion; non-author J (skeptic's review, no `arrowPaths` code) agrees on a 3 746-step sample (n = 10, 11, 12) and gives J = 1 on all 7 controls. End(T) certificate: toolsmith code; non-author only at the 22 hit steps (E-395). Not covered: R steps at n = 10, 11, depth >= 5 at n = 10, 11, depth >= 6 at n = 12 (where E-379's J = 1 step lives), other n = 12 groups.
Result: J != 0 at no step; combined YES 236 304, NO 0. Controls: E-357 b6 F7 and a6 F8, E-080 @4 and E-379's four depth-7 exit steps all J = 1, verdict NO 7/7 (the certify leg alone says YES there by design: it tests End(T) = child, not tilting).
Consequence: H-023's J = 0 premise is checked, not assumed, at depth 4 on this sample (E-392's open point). The non-author J is sampled only.
Reproduce: see the submission's Reproduction (`workshop/rounds/157/toolsmith_d4j.py controls|exits|hits`, shard scripts `toolsmith_d4j_shards.sh`, `toolsmith_d4j_n12*.sh`).

---

## E-400 — H-023 backlog / H-033: H-031 retired as moot for the library (no library call can meet its hypothesis); Elagin-Lunts 1901.09461v2 Lemma 6.3 is the per-object form of Lemma U, every slope lies in [lSdim, uSdim], and the end law's upper half in rate form is equivalent to uSdim = s_max, lSdim = s_min; seven literature files written; E-272's Ladkani source holds for algebraically closed k
*2026-12-18* · **`workshop/rounds/158/scholar.md`** · *workshop round 158, scholar, refereed by skeptic (accept)*

Scope: literature and code reading only. (a) `procedure.mutateAtVertex` refuses cyclic D(i) (`allowCyclic=False`, l. 323-328); the four library call sites (`mutation.py` l. 41, `procedure.py` l. 771, 773, 799) never pass `allowCyclic`; a degree-1 loop puts i on a cycle (E-279). The referee re-ran `tests/test_cyclic_warning.py` (7 passed) and the grep. H-031 stays a true-or-false statement about dg models; only its role for the library is retired. (b) EL Def. 5.3, Prop. 5.5, Lemma 6.3, Prop. 5.13, Rem. 5.10 and KOT Lemma 2.3, 4.1, Thm 4.2 matched in LaTeX by two readers. The phase-to-degree step (KOT route to a bounded lo offset from a stability condition with gldim sigma = s_max) is the author's own, checked by the referee. The bounded-offset form of the end law is in neither paper; KOT is over C. Not claimed: uSdim = s_max at any algebra. (c) Retired as unread or unneeded: 1101.3233, Bruning 5.1, math/0101145, Forre 2.6. E-272 reads Ladkani math/0702060 for arbitrary algebras but Sec. 5.2 and BHL l. 480 fix k algebraically closed; base change as E-339, no NO changes. Files: `research/literature/` EL, KOT and `round158-owed-literature-notes.md`.

Reproduce: `timeout 5m .venv/bin/python -m pytest -q tests/test_cyclic_warning.py`; `grep -rnE "allowCyclic" quivermutation/`.

---

## E-399 — H-033 / T3-T8: Lemma U's bounded offset of nu^k S_i holds at the complete-intersection Fuchsian LNAs N_15(3), N_15(8) (via LMR's proved case) and N_14(4), N_14(5), N_14(6) (under LMR Conj 5.7), GIVEN the graded Gulliksen finiteness (G), quoted from memory with no number; the six non-CI two-family LNAs, where the end-law data come from, stay open
*2026-12-18* · **`workshop/rounds/158/theorist.md` (`theorist_homcx.py`, `theorist_envelope`/`theorist_ext.py` r155)** · *workshop round 158, theorist, refereed by skeptic (minor revision, all items done)*

Scope: a conditional proof (Serre duality in stable CM^Z R with S = (1)[1], Gulliksen finiteness over k[chi_1, chi_2], slice j = k of a pointed cone) giving lo(nu^k S) >= -s_max k - C and hi(nu^k S) <= -s_min k + C with slopes s_i = 1 + 2/d_i. The grading sign matters: [2] = (d) fixes chi_i of bidegree (2, -d_i); the opposite sign would give slopes 1 - 2/d_i. C not computed. Envelope consistency to k = 200 at N_15(8), N_15(3), N_14(5); planted wrong slope pairs drift (the script prints "bounded offsets" on planted runs too, read the spans). Complex-level check at gl.dim 3-6: 0 of 36 842 cross-family pairs with Hom^* != 0, planted wrong Hom complex caught. Lemma O has no step depending on gl.dim; this is an annotation to E-393 (whose scope already read "finite global dimension"), whose 7 algebras have g = 3 to 6. Not covered: N_14(7), 00334403330, N_17(6), N_16(7), 0044055000, 0033440400 (no known CI model), non-CI types, (G)'s source.

Reproduce: `.venv/bin/python workshop/rounds/158/theorist_homcx.py <REL> 12 5` (with and without `--plant`).

---

## E-398 — F-055 replicated with a column-moment search that never builds the commutant: NO on 19 of 19 q_S-separated pairs, YES on 19 of 19 controls (n = 9..12, E-292's pairs only; also NO on the group-of-140 pair, search-only); 12 of the 19 NOs also follow from non-conjugacy of Phi, q_S alone carries 7
*2026-12-18* · **`workshop/rounds/158/experimentalist.md` (`experimentalist_zcong.py`)** · *workshop round 158, experimentalist, refereed by theorist (minor revision, all items done)*

Scope: n = 9..12; E-292's 19 cross pairs, 19 controls and the group-of-140 pair with its control; slack 0.5 and 5 give identical verdicts; float bound (the weakest step), not interval arithmetic; plants: 120, of which 18 undecided at a 2 000 000-vector cap; decided YES plants 67 of 80, all YES; NO-b plants (35 decided) check only false YES. Power: a false NO is guarded by the YES controls and plants, not by the known-NO pairs. Own Cartan builder asserted equal to `coxeterTables.lnaCartanMatrix` on 40 algebras. Narrows E-356's note "no q_S-independent NO control": 12 of the 19 NOs also hold because Phi_a, Phi_b are not conjugate in GL_n(Z) (already F-047 / E-259, E-265); the 5 rows of F-055 "by q_S alone" are 2 with Phi-conjugacy and 3 (n = 11 sizes 36, 242, 282) on q_S plus search. F-055's own reproduce script no longer runs in the current `.venv` (cypari missing); this replication needs no cypari. lam < 1.5 on the NO side untested.

Reproduce: `timeout 10m .venv/bin/python workshop/rounds/158/experimentalist_zcong.py` (see the submission for arguments and `experimentalist_zcong.out`, `_s5.out`).

---

## E-397 — H-033 / T3-T8: D vs S_w is K0 arithmetic: no class at N_16(7) separates them, nor at any algebra with n <= 13 when Phi is semisimple on the pieces of T (degree bound 6, 10, 15 -> 14); no off-line D-yes indecomposable among 590 chains and 2 122 cones built at N_16(7); E-391's chi types re-run independently on six algebras, all match
*2026-12-17* · **`workshop/rounds/157/maverick.md` (`maverick_offline.py`, `maverick_cones.py`, `maverick_fphi.py`)** · *workshop round 157, maverick, refereed by theorist (minor revision, 4 items done)*

Scope: (1) a proof for any class where Phi is semisimple on the pieces it touches; a separating class needs chi of degree >= 14 (phi(6)+phi(10)+phi(15)), so E-391's 0 on 3.1 M uniserials is forced for n <= 13; the n = 5-13 and N_n(r) n = 14-24 index scans are consistency checks (semisimplicity not checked in the latter). (2) At N_16(7), Lemma O (E-393) with f = Phi_3 Phi_6 Phi_12 puts the Phi_2 part of any nu-periodic object on its family's line (`maverick_fphi.py`, exact). (3) Construction search, N_16(7) only: all 590 chains of projectives, cones of generic chain maps (one random map per cone, GF(2^31-1)); 476 first-generation off-line D-yes cone classes are classes of direct sums only, 0 off-line D-yes indecomposables, all 296 D-yes indecomposables return. Not "none exists".
Power: (3) has no positive control for off-line objects (none known); the pipeline finds 168 on-line D-yes bricks that all return.
Consequence: D and S_w cannot be separated by any object at N_16(7); the only live separation is D vs the line reading S'. Closes the "separate D from S_w with a complex" half of H-033; H-033 stays OPEN.
Reproduce: the seven commands in the submission's Reproduction (`workshop/rounds/157/maverick_*.py`).

---

## E-392 — H-023 Step 4 / T5: E-389's Lemma-H-only certificate says YES at all 236 292 gate-admitted F steps of depth-<=4 balls (400 random LNAs n = 10, 200 n = 11, seed 155) and at E-390's 12 'other' hit children, 0 NO; B' 2/2 NO; the 240 756 same-dimension plants are NO by construction (REL is live, one fact, not 240 756 independent tests) -- n = 10, 11, depth <= 4, F side only, J not checked at depth 4
*2026-12-15* · **`workshop/rounds/155/experimentalist.md` (`experimentalist_d4cert.py`)** · *workshop round 155, experimentalist, refereed by skeptic (minor revision, all 3 items done)*

Scope: acyclic parents, default gate, `child_of` children; depth-4 F balls of 400 of 4 862 n = 10 and 200 of 16 796 n = 11 LNAs (seed 155, E-390's roots excluded; dedup per ball, so a child met from two roots counts twice); 163 663 of the steps are at depth 4, 31 761 of them 'other'. No cyclic child occurred. Not covered: R steps, depth >= 5, n <= 9 at depth 4, n >= 12. The certificate does not compute J.
Result: second, Groebner-free proof (the certificate of E-389, imported unchanged) that the library child is isomorphic to End(T) at the depth-4 children where Cartan matrix + profile cannot decide (E-390): 12/12 on E-390's hits, 0 NO / 0 skip / 0 error on the fresh balls. Controls: B' (a4) NO 2/2. All 240 756 plants (182 delta-certified non-isomorphic same-profile, 311 equal-delta, 240 263 profile-changing) are NO, but at a YES child a same-dimension plant is NO by construction, so this shows only that the REL check is not vacuous; soundness of YES rests on the argument (surjective algebra map between spaces of equal dimension). By-product (capped, 20 tries): depth-4 'other' children with a certified same-profile non-isomorphic degeneration: 71 of 17 177 (n = 10), 58 of 14 584 (n = 11), about 0.4 %, all with moves F_a F_a F_b F_c up to order. The plant rng was first seeded by `hash()` (not reproducible); regenerated with crc32 seeding, certificate tallies unchanged.
Consequence: Step 4 now has a certificate at depth 4 on a sample; Step 3 (J = 0) is covered at depth <= 3 only (E-385), so a per-step derived equivalence follows only to depth 3. H-023 stays OPEN: cyclic-through-i* at depth 4, depth >= 5, J at depth 4, the D^b form of Keller 3.12 (F1, F2 UNVERIFIED).
Reproduce: `timeout 10m .venv/bin/python workshop/rounds/155/experimentalist_d4cert.py hits`; ball shards (seeded files `experimentalist_d4cert_seeded_n{10,11}_*.out`) in the submission's Reproduction.

---

## E-393 — H-033 / T3-T8: Lemma O: two nu-periodic objects of different slopes q/p are Hom^*-orthogonal in D^b(A) for any A of finite global dimension; hence a nonzero object has one slope, E-391's Euler orthogonality holds for all objects wherever both families return, and none of the 361 non-family uniserials of the 7 recorded two-family LNAs returns at any k; the upper half of E-375's end law is NOT proved (reduced to a bounded offset for the n simples, Lemma U)
*2026-12-15* · **`workshop/rounds/155/theorist.md` (`theorist_*.py`)** · *workshop round 155, theorist, refereed by maverick (minor revision, items 1-5 done; item 6 is a request to the scholar)*

Scope: proofs for any finite-dimensional A of finite global dimension g with Serre functor nu (slope q/p: nu^p Y ~ Y[q]); data at the 7 recorded two-family LNAs (listed in the submission; they include N_14(5), N_14(7), N_17(6), 0033440400, 00334403330), 361 non-family uniserials, Hom-level cross-family 0/432 (forced by O). Proof of O: with N = pp', nu^{Nj} acts on Hom(X, Y[i]) as a shift by j d, d = q'p - qp' != 0; perfect X and bounded Y make Hom vanish for large shift. O1: Hom(Y, Y) = 0 if Y has two slopes. O2: an object with Hom^* != 0 to objects of two slopes is not nu-periodic. Lemma W (cohomological window) gives linear growth of width and the lower half of the end law; Lemma U reduces the upper half to the simples. Presumably folklore (cf. the two-shift certificate E-346); no statement found in `research/literature/`; Elagin-Lunts / Kikuta-Ouchi-Takahashi (Serre dimensions) to be read by the scholar.
Consequence: E-391's 0 failures on 2 435 algebras are a check that could have refuted D at those algebras, not an independent law (orthogonality is a theorem there). E-375's "no O-only or K0-mixed uniserial returns" is now proved at the 7 algebras by O2 (the earlier version used a width argument). The (D) rule's r-part and the CI-degree reading are untouched.
Reproduce: the 7 commands in the submission's Reproduction (`workshop/rounds/155/theorist_*.py`, 3 to 112 s wall each).

---

## E-394 — S-1 / H-026: the even-n failure of H-026 (E-307) is a tree isomorphism by Fosse arXiv:2305.06642v1 Thm 4.2: a lone 3 at (h, m) is derived equivalent to the star T(2, h+2, m+2), deleting a free head vertex shortens the head arm, and the two image stars T(2, h+1, m+2), T(2, h+2, m+1) coincide exactly when h = m; at h = 0 the key level breaks at n = 12 (D_12 key collision, 389 rows, 384 undecided)
*2026-12-15* · **`workshop/rounds/155/scholar.md` (`scholar_checks.py`)** · *workshop round 155, scholar, refereed by experimentalist (minor revision, all 6 items done)*

Scope: lone-3 key classes (relation of 3 arrows at (h, m), h + m + 4 = n), head-end deletion of vertex 1 at K >= 1. Star identity: n = 5..24, 230 rows; whole key classes h >= 1: n = 10..15, no cap; h = 0: n = 8..15; derived level (independent check d'): almost-separate rows only, n = 12..14 (13-35 % of a class), 8 445 rows pass, swapped-arm control fails on 7 781 of 7 781 off-centre rows. Not covered: n >= 16, derived level off the almost-separate rows and at h = 0, non-lone classes. (Thm 4.2 = existence of the quipu, Lemma 4.4 = non-equivalence of distinct quipus, Thm 4.5 = quipu to LNA; numbers matched in the v1 PDF.)
Result: H-026's K0 = min(h, m) on almost-separate rows is a corollary of Fosse's quipu theorem (partly a rediscovery: E-135, E-146, E-325 (ii) had the symmetry); E-307 is the identity T(2,h+1,h+2) = T(2,h+2,h+1). For h = 1 up to 5 (6 at n = 15) image keys appear, from non-almost-separate rows at K = 1. At h = 0, n = 12: 389 of 965 rows delete to two other keys, so key-level K0 = 2 there; 5 of the 389 are certified not piecewise hereditary, 384 undecided. This is a Coxeter-polynomial collision with D_12, not a derived counterexample. New relative to E-301 (h = 0 only at n = 13).
Consequence: H-026's SUPPORTED stands for h >= 1, odd n at key level; its restatement must exclude h = 0. The scholar proposes closing S-1 / H-026; the decision goes to the round-156 ledger.
Reproduce: `.venv/bin/python workshop/rounds/155/scholar_checks.py stars 24`; `... h0 8 15`; `... indep 12 14` (111 s, 38 s).

---

## E-391 — H-033 / T3-T8: D and the piece-level slope reading S_pc part ways (N_16(7) pre-registered, nu at two primes; 0044055000; 3 recorded LNAs); S_w (shared pieces as wildcards) = D on 3.1 M periodic uniserials of every LNA n <= 13 and N_n(r) n = 10-17 by an identity, not independent evidence; the two families are Euler-orthogonal at 5 chi types only (uniserials only)
*2026-12-14* · **`workshop/rounds/154/maverick.md` (`maverick_pieces.py`, `maverick_dscan.py`, `maverick_iter.py`, `maverick_prereg.md`)** · *workshop round 154, maverick, refereed by experimentalist (minor revision, all required items done)*

Scope: uniserial modules only; nu runs at N_16(7) (91 uniserials, GF(2^31-1) and GF(2)) and 0044055000 (50 uniserials, one prime); 3 recorded algebras re-read; K0 scans exact; Euler-orthogonality tested at 5 chi types (n = 12: 319 algebras, n = 13: 2 116 algebras / 43 568 ordered pairs, N_n(r)); the Euler test was formed post hoc on 5 algebras. A line-level reading S' is not separated from D by any module tested.
Result: S_pc (one rate per primary K0 piece) is false: at N_16(7) both nu-families touch the Phi_2 piece and both return (pre-registered S_pc said NO; D said YES to exactly the 21 that returned); also at 0044055000 and 3 recorded LNAs. S_w agrees with D by the identity "D != S_w iff eps = -1, some m in M has L/2 | m, no m in M has L | m" (eps/p0 pairing checked on every row), so "0 exceptions" is not separate evidence. Cross-family chi = 0 on every tested pair that shares the Phi_2 piece (0 failures); baseline for non-returners 31 of 414 line tests.
Consequence: H-033's D rule stands where tested; slope readings by piece are out. Not an R-entry (S_pc was never recorded as a belief).
Reproduce: see Reproduction in the submission, e.g. `.venv/bin/python workshop/rounds/154/maverick_pieces.py 77777777700000 --plant`; `timeout 10m .venv/bin/python workshop/rounds/154/maverick_dscan.py all 10 --show 3`.

---

## E-390 — H-023 Step 4 / T5: a held-out positive control for E-387 exists among 'other' children at depth 4 only: in depth-4 F balls of 40 random LNAs (n = 10, 11) plus a4's root, 12 'other' library children (12 non-isomorphic algebras, 6 binomial cores, 4 up to chain length) have certified same-Cartan same-profile non-isomorphic flat degenerations and E-387's frozen criterion flags all 12; 9 more are free diamonds (a4's mechanism); none at depth <= 3 in E-387's 2 295 children
*2026-12-14* · **`workshop/rounds/154/skeptic.md` (`skeptic_degen.py`, `skeptic_hunt.py`, `skeptic_audit.py`, `skeptic_mindepth.py`, `skeptic_sig.py`)** · *workshop round 154, skeptic, refereed by theorist (minor revision, all 4 items done)*

Scope: acyclic F steps, default gate; one-parameter flat limits only (40-80 random weight/substitution tries per child, sparse); depth <= 4 balls of 25 random n = 10 and 15 random n = 11 LNAs plus 303500030; 40 of 21 658 LNAs; R steps, depth >= 5, n >= 12 not covered. Held-out power is claimed on the 12 'other' children; the 9 diamonds are a4's calibrated mechanism. All 22 hits at minimum depth 4 (BFS).
Result: E-387's criterion says B-PRIME on 12/12 held-out children (non-isomorphism certified by delta = dim Der_E, iso-free); iso_checked refuses 40/40 certified plants (NO:groebner). Every child is still isomorphic to End(T): no counterexample to Step 4. Cartan matrix and profile alone cannot certify a depth-4 child; the Groebner leg is load-bearing. `idealBasis` (16/16 span-changing corruptions caught) and `_nullSpace` (4/4) audited: nothing to fix. Depth <= 3 "no wrong ideal" (E-387) is a sampled statement.
Consequence: any proof of Step 4 that uses "child determined by dimensions and profile" fails at depth 4; E-387's depth <= 3 reading unaffected.
Reproduce: `timeout 10m .venv/bin/python workshop/rounds/154/skeptic_degen.py controls --family`; further commands in the submission's Reproduction.

---

## E-389 — H-023 Step 4 / T5: a per-step certificate "library child is isomorphic to End(T)" with End(T) built from the parent by Lemma H alone says YES at all 152 409 gate-admitted steps of E-385's n = 8, 9 depth-3 balls (10 885 'other' children) and at 60 library children with a cycle through i* (plus 1 050 `child_of`-refused cyclic children, certified as reduce(mutateAtVertex), not search steps); NO on a4's B' (2/2)
*2026-12-14* · **`workshop/rounds/154/toolsmith.md` (`toolsmith_lemmah.py`)** · *workshop round 154, toolsmith, refereed by skeptic (minor revision, all 3 items done)*

Scope: F side, acyclic parents, default flags; E-385's n = 8, 9 depth-3 balls (step counts match E-385: 27 900 and 124 509), E-357's 16 n = 11 rows, 3 hand cases; cyclic children from random parents only (the LNA balls have none); not n = 7, 10, R steps, depth >= 4. NO means "not certified by this arrow map", not non-isomorphism. The k*-column homotopy code is never exercised on a cyclic child. Engine plants cited from the referee's uncommitted script.
Result: the certificate (REL, SURJ, DIM checks, library routines blocked while it runs) agrees with E-385 by an independent route on the acyclic balls (no new fact) and covers the cyclic-through-i* library steps for the first time (60). Soundness controls: B' NO 2/2; no engine plant that changed the computation gave YES.
Consequence: Step 4 at depth <= 3, n = 8, 9 now has two independent certificates; depth >= 4 (where E-390 shows Cartan/profile are insufficient) is the next test.
Reproduce: `timeout 10m .venv/bin/python -W ignore workshop/rounds/154/toolsmith_lemmah.py controls`; ball shards in the submission.

---

## E-388 — H-010 / T7 parked, not closed (record review, first-move counts of the 8 capped cells: 168 shards, about 2.5 h); and H-033 realisability: for codim-2 graded complete intersections over an algebraically closed k, each Eisenbud axis is carried by a graded indecomposable MCM module (Bergh-Jorgensen 1509.07828v1 Cor 5.2 plus a direct-sum step), complete-intersection Fuchsian types only
*2026-12-13* · **`workshop/rounds/153/scholar.md` (`scholar_mcm.py`)** · *workshop round 153, scholar, refereed by maverick (minor revision, all 4 items done)*

Scope: A: record only, no cell searched. B: Bergh 0708.3914v1, Bergh-Jorgensen 1509.07828v1 (Sect. 2, 4, 5), Burke-Walker 1205.2552v1 (Sect. 8) read from LaTeX/PDF; Z-graded codim-2 CI over algebraically closed k only; no module computed; non-CI types and torsion gradings not covered. Avramov-Iyengar, Avramov-Buchweitz, Stevenson not read.
Result: A: H-010 has no proof and no clean YES control, so the 8 capped cells could only add a NO the harness can detect but no control backs; recommendation park (reverses E-367's own "run them, then park", reason in the submission). Status of H-010 unchanged (SUPPORTED). B: the existence half of H-033's "exactly two families" holds for CI Fuchsian types; the "exactly" half and non-CI types stay open (E-374 "Not shown" narrowed). Referee reproduced `scholar_mcm.py` (11 found, 3 planted wrong numbers missing) and the 168 count.
Reproduce: `.venv/bin/python workshop/rounds/153/scholar_mcm.py`.

---

## E-387 — H-023 Step 4 / T5: on 2 295 random 'other' children (n = 8, 9, 10; depth <= 3 F balls of 550 random LNAs) no same-Cartan same-profile wrong ideal turns up in a move family widened until it found B' at a4: 23 440 plants (18 696 pure coefficient rescalings, 4 744 structural) all proved isomorphic, 83 279 profile-changing plants all refused
*2026-12-13* · **`workshop/rounds/153/experimentalist.md` (`experimentalist_bprime.py`, `experimentalist_bprime_resp.py`)** · *workshop round 153, experimentalist, refereed by theorist (minor revision, all required items done)*

Scope: F side, default flags; 2 295 'other' children of the random sample, middle shards included. The family (one- and two-relation changes with repair) was widened after the pre-registered one-change family failed the a4 control, so a4 is a calibration case, not a held-out control; no held-out same-profile positive exists, so the family's power away from a4 is undemonstrated. The structural plants occur only where a relation's slot holds a path outside its support. The referee's wider family (more coefficients, three-relation changes) on 462 children also found nothing; n = 8 re-run by the author (188/188 none, 6 372 plants iso). Not a rigidity proof.
Consequence: no counterexample to Step 4 among 'other' children in this sample; H-023 stays OPEN.
Reproduce: `.venv/bin/python workshop/rounds/153/experimentalist_bprime.py --help` (shard commands in the submission).

---

## E-386 — H-023 Step 4 residue / T5: for an acyclic parent every pre-Note child (cyclic through i* or not) is finite-dimensional with all paths of weight >= lam + 2 in I' (Lemma B, proved); with a minimal generating set of relations every Note substitution is a Tietze move, so `reduce` is an isomorphism (Lemma N, proved); without minimality it fails (2 self-referential Notes among 460 children of unminimized parents, where the old `reduce` hangs)
*2026-12-13* · **`workshop/rounds/153/theorist.md` (`theorist_cyc.py`; `quivermutation/procedure.py`, `tests/test_procedure.py`)** · *workshop round 153, theorist, refereed by skeptic (minor revision, all 4 items done)*

Scope: any acyclic parent with uniform relations of length >= 2 at any vertex `mutateAtVertex` accepts (gate and J not used); (b) needs minimal generators, true for LNAs and `reduce` outputs on acyclic quivers. Cyclic children re-expanded as parents not covered. Checks: 1 507 cyclic-through-i* children, 735 exact weight-bound runs, 0 failures in minimal runs; skeptic reran all five commands identically, and walked LNA balls (n = 6 depth 7, n = 7 depth 3, n = 8 depth 4, about 123 000 steps) with no cyclic child, no guard error, no hang.
Library change: `reduce` now raises `SelfReferentialNoteError` on a self-referential Note, except in the single-monomial case where the arrow is correctly set to zero (`_aCycleKillsTheArrow`); 24 tests pass, 1 451 non-slow tests passed at referee's run.
Consequence: E-384's Scope sentence "E-382's cycle condition already implies a replacement does not contain its own arrow" is true only for minimal relations. This closes Step 4's finite-dimensionality/`reduce` residue for acyclic minimal parents; the D^b form of Keller 3.12 and the 'other' children as a class are still open.
Reproduce: `.venv/bin/python workshop/rounds/153/theorist_cyc.py --help`.

---

## E-385 — H-023 / T5 on LNA balls: depth-3 F balls out of every LNA at n = 7, 8, 9 (depth 2 at n = 10; depth 3 on 120 of 4 862 n = 10 LNAs, head, middle and tail) have 0 of 316 879 checked gate-admitted F steps with J != 0, a library disagreement, a non-iso End(T) (so no SNF/Coxeter change) or a single-diamond child with >= 2 free classes; 19 210 'other' steps are unclassified (m = 0 screen at n <= 9 only); full Hom complex tilting on all 23 523 depth-3 steps at n = 7, 8
*2026-12-11* · **`workshop/rounds/151/experimentalist.md` (`experimentalist_ball3.py`, `experimentalist_homd3.py`)** · *workshop round 151, experimentalist, refereed by theorist (minor revision, all 5 items done)*

Scope: F side only, acyclic children, default flags; n = 7, 8, 9 depth 3 from every LNA; n = 10 depth 2 from all 4 862 LNAs and depth 3 from 120 of them (the first and last 40 are not representative: the referee's middle shard, LNAs 2400..2439, has 5 076 steps, 0 FLAG, 384 'other' children, up to 8 paths in a slot, and is included). "No relation with more than 4 terms" holds at n <= 9 only. The SNF/Coxeter leg is not independent: J = 0 + ISO (Cartan congruence, Happel) implies it, so it tests the code only. ">= 2 free classes" is tested on single-diamond children only; 19 210 'other' children are not classified. Power: the four pre-registered controls say NO (E-080; b6/a6; rig(a4) free = 2; the (aba, bab) S_i != 0 plant, which the gate refuses), and 7 810 of 7 810 in-ball planted ideals with a changed profile are refused, all at the Groebner stage of `iso_checked` (printed at n = 7 and the middle n = 10 shard only): the plants test ideals with a changed profile, not dimension-preserving ones. Result: no counterexample to H-023's J = 0 premise or to E-377 Step 4 in the range; the full Hom complex (referee's script, copied) is tilting on 4 137 / 4 137 (n = 7) and 19 386 / 19 386 (n = 8) depth-3 steps. Extends E-378 (depth 2, n <= 8). Reproduce: `.venv/bin/python -W ignore workshop/rounds/151/experimentalist_ball3.py controls` and `... experimentalist_ball3.py 7` (more commands in the submission).

---

## E-384 — H-023 Step 4 / T5: maverick's L-b, L-c, L-d (E-382) machine-checked at the 16 E-357 steps, every depth <= 2 F step out of the LNAs n = 5-8 and 5 447 random small acyclic steps (seeds 151, 7, 1, 2, 3): the library's i*-row and i*-column are element by element the kernel and cokernel of Lemma H, `reduce` is a certified isomorphism, and appending the first available r·gamma and/or alpha·rho leaves the reduced child unchanged (6 878 steps); `reduce` is also an isomorphism on 1 038 sampled children with a cycle through i*; `procedure.py`'s step-7 docstring corrected and pinned by tests
*2026-12-11* · **`workshop/rounds/151/toolsmith.md` (`toolsmith_lemmas.py`; `quivermutation/procedure.py` docstring, `tests/test_procedure.py`)** · *workshop round 151, toolsmith, refereed by maverick (minor revision, all 3 items done)*

*(Annotated round 153: the cycle-condition sentence below, that a replacement does not contain its own arrow, holds only for a minimal generating set of relations; see E-386.)* Scope: F side, no n >= 9 ball, no depth >= 3. L-c tests only the first available r·gamma and alpha·rho, no combinations (44 % of the ball steps have one, 411 of 4 390 random ones). The cyclic-child result is a sample (1.9 % skipped), finite-dimensionality assumed by truncation stability; the substitution is a Tietze move, and E-382's cycle condition already implies a replacement does not contain its own arrow, so only finite-dimensionality is open for cyclic children, and no claim for allowCyclic. Power: element-level, from 377 sign plants that keep the Cartan matrix (1 425 with seeds 7, 1, 2, 3), all NO; the other plants (drop, false, LD-drop) change dimensions and add no element-level power; L-c's NO side is quiver-level only (every LC-plant changes the arrow set). Code: doc-only change to the step-7 docstring of `procedure.py` with two tests (`tests/test_procedure.py`: 21 passed). Result: machine support (not a proof) for Step 4's L-b..L-d in the range; the library-vs-Fosse identification stays a reading of `procedure.py` (E-382). Reproduce: `.venv/bin/python -W ignore workshop/rounds/151/toolsmith_lemmas.py e357` (and `hand`, `ball 5`..`8`, `random`).

---

## E-383 — H-023 Steps 3-4 / T5 at n = 11, 16 E-357 rows (two walks, F side): a non-author rebuild of the End(T) table reproduces `certify()`'s Hom dimensions on 16 of 16 rows and its multiplication table exactly up to an explicit change of basis; planted tables are rejected (associativity broken 16/16, one product zeroed 15/15) and planted non-chain basis vectors are reported NO (21/21)
*2026-12-11* · **`workshop/rounds/151/skeptic.md` (`skeptic_endtab.py`, `skeptic_endtab_ctrl.py`)** · *workshop round 151, skeptic, refereed by scholar (minor revision, all 3 items done)*

Scope: n = 11 only, the 16 rows of `149/toolsmith_si_cert.out` (b6 and a6 are J = 1 rows); acyclic parents. Inputs (library children, `relationsFrom`) are shared with the toolsmith, so a library-child error would hit both codes. Not rebuilt: the iso verdict, J, S_i, `certified` itself. Homotopy invariance of the transport test exercised on b5 and a3 only (the quotient matters on 2 of 16 rows). Power: ASSOC and COMP plants on the toolsmith's own table with every Hom dimension kept (b8 has no COMP plant); a rescaled but isomorphic table is SAME for the basis-free test; the PDROP count 92/94 repeats E-368's parent-side count and is a control on this code, not new power. Result: the End(T) table at the E-357 steps is independently reproduced, which closes the "non-author End(T)-table rebuild" request of rounds 149-150. Reproduce: `.venv/bin/python -W ignore workshop/rounds/151/skeptic_endtab.py all`; `... skeptic_endtab_ctrl.py`.

---

## E-382 — H-023 Step 4 (library child = Fosse's printed rule) is a statement about the code, not a theorem: reduced to a line-by-line reading of `procedure.py` plus hand lemmas (step-7 tails, redundant relations out of i, `reduce` preserves the isoclass for children with no cycle through an endpoint of a substituted arrow); at Fosse Ex. 3.1 the library child is End(T) of the Okuyama-Rickard complex by a hand isomorphism
*2026-12-10* · **`workshop/rounds/150/maverick.md` (`maverick_or.py`, `maverick_or.out`)** · *workshop round 150, maverick, refereed by theorist (minor revision, all 4 required items done)*

Scope: gate-admitted (default flags) steps of finite-dimensional kQ/I; hand End(T) computation at ONE step only (Fosse 2112.08129v2 Ex. 3.1, n = 7, i = 3, J = 0). Lemmas L-b to L-d are hand proofs, not machine-checked; L-c's converse uses G3 / acyclic D(i) (E-222); L-d is proved for children with no cycle through an endpoint of a substituted arrow (a cycle through i* left open; the referee's r = alpha(gamma+gamma') case is covered). "child = End(T)" here is the same statement as "child = End(T)^op" in E-257/E-365/E-368/E-377 (module-side convention). Power: the script checks dimensions only; the planted step-7-drop control changes 4 Hom entries (NO where NO is true); Fosse's printed presentation matches. Result: no theorem supplies Step 4; it is a proof relative to `procedure.py`, in the sense of E-187. Reproduce: `.venv/bin/python workshop/rounds/150/maverick_or.py`.

## E-381 — H-023 Step 6 / L4: Keller math/0601185v5 Thm 3.12 ("Rickard", in the form of Keller 1994, l. 1063) is about unbounded D(Mod) of right dg modules with no field or finite-dimensionality hypothesis; the D^b(mod) form is not stated in the paper and follows only with F1, F2 (UNVERIFIED as citations) and F3 (child has finite global dimension; holds for acyclic parents); Fosse's printed rule matches the library step by step, so Step 4 is a code-reading statement
*2026-12-10* · **`workshop/rounds/150/scholar.md` (`scholar_l4.py`, `scholar_l4_keller.out`, `scholar_l4_fosse.out`, `scholar_l4_step7.out`)** · *workshop round 150, scholar, refereed by skeptic (minor revision, all 3 required items done)*

Scope: Keller e-print (sha256 as in E-377) Section 3, whole paper searched with line-break-tolerant patterns (listed in the submission); Fosse Lemmas 5.1, 5.7, Remark 5.6, Thm 3.1 proof and Section 6 example; `procedure.isMutable`/`mutateAtVertex`. Found: Fosse l. 137 misprint (harmless), `procedure.py` docstring misreads Fosse's step 7 (wrong sentence, code right). `isMutable` does not check Fosse's sufficient hypothesis (J = 0 supplies it); the exact test is `mutation.isTiltingAtVertex` under `refuseNonTilting` (default off). Power: planted "Rickard = 3.11" prints NO MATCH; planted step-7 tail-dropping library loses Fosse's printed relation; the first-version text search missed l. 906-908 (line break), the revised one finds it. Reproduce: `.venv/bin/python workshop/rounds/150/scholar_l4.py keller|fosse|step7`.

## E-380 — H-023 / E-371 at n = 11 (b5, a4, a5): a non-author rebuild of `cohom()`/`torsion()` from the child presentation reproduces `skeptic_cohom2.out` and round 146 on 16 of 16 rows and confirms H_2(Z) = 0 at b5, a4, a5; 18 of 20 planted wrong ideals are flagged; B' (a4) and an a5 relation drop are not (cohom() is not an isomorphism test)
*2026-12-10* · **`workshop/rounds/150/experimentalist.md` (`experimentalist_cohom3.py`, `experimentalist_cohom3.out`)** · *workshop round 150, experimentalist, refereed by toolsmith (accept)*

Scope: the 16 rows of E-368/E-371, F side. Code written from the spec, imports nothing from `workshop/rounds/`; inputs are the library children (same input kind as E-378, so a library error in the child would affect both; the End(T)-table side is still only rebuilt by its round-146 author). Controls: octahedral poset dim H_Q = 1, test matrix Smith [2, 6, 12]; a first buggy run matched 0 of 16 (the comparison can say NO); referee reran in 6 s, byte-identical. Clears the blocking check of E-371/E-378's F candidate at the cohomology level. Reproduce: `.venv/bin/python workshop/rounds/150/experimentalist_cohom3.py`.

## E-379 — H-023 / T10 at n = 12 and n = 11: the depth-7 step that takes a pure-F walk out of SNF class 3040500030 (and 3050040030) has J = 1 (silting, not tilting; 4 walks of 7 F-steps), so E-376's crossing is a second instance of F-057's mechanism, not a hole in H-023; S_i = 0 at all 16 n = 11 rows; the gate refuses all 76 sampled on-cycle vertices (re-test of E-359)
*2026-12-09* · **`workshop/rounds/149/toolsmith.md` (`toolsmith_exit.py`, `toolsmith_si.py` with callables `certify`, `fosse`; paths in `toolsmith_exit_paths.jsonl`)** · *workshop round 149, toolsmith, refereed by experimentalist (minor revision, all required items done)*

Scope: (1) n = 12, F side, flag-off depth-7 balls of the 14-class (tail (1,1,20)) roots 3040500030 and dual 3050040030; replay of all 4 extra nodes, 28 steps; the referee ran 3040400030 (33-class) flag off at depth 7: 0 crossings of 8 695 / 9 603 nodes. (2) 16 n = 11 E-357 rows; 29 random finite-dimensional cyclic parents (76 on-cycle vertices, 22 with S_i > 0), which only re-tests E-359 (the gate is constant on them): the S_i link rests on E-369's argument, not on the sample. Steps 1-6 of each walk are tilting (J = 0, H[-2,-1,1,2] = 0); step 7 (SNF (1,1,20) -> (1,1,12)) has J = 1 by three computations, T a 2-term complex so silting needs H[1] = 0 only, End^0(T) iso child. The library takes it because `refuseNonTilting` is off (search.py:292). Not done: independent `cohom()` rebuild.

## E-378 — H-023 / E-371 at n = 11 (b5, a4, a5) and depth <= 2 F steps from LNAs n = 5-8: b5 and a5 are determined by Cartan + profile; a4 is not (one other orbit B', a degeneration of the child, rejected by the Groebner step 5 of 5); second implementation of `cohom()` reproduces round 146 on all 16 rows (by the author of the first check, not a non-author rebuild); no flag for J, iso_checked or SNF at depth <= 2
*2026-12-09* · **`workshop/rounds/149/skeptic.md` (`skeptic_cohom2.out`, `skeptic_ball2.py`, `skeptic_ball2_n5.out`, `skeptic_lines.out`)** · *workshop round 149, skeptic, refereed by maverick (minor revision, all required items done)*

Scope: (A) the 16 rows of E-368/E-371, F side; (B) classification of admissible ideals with the child's quiver, Cartan matrix and profile at b5, a4, a5 only (structure asserted in code); (C) gate at default flags on 13 cyclic plants (admitted only with `allowCycleAbove`); (D) depth <= 2 F steps from every LNA n = 5-8 (8 514 J = 0 steps at n = 8), full Hom complex n = 5-7 only. The a4 configurations form an A^2 family, the child the open orbit; Gabriel rigidity in the full variety not checked. Coxeter polynomial has no power on b6/a6 (only SNF separates). Not covered: R steps, depth >= 3, n >= 9, the 3 / 35 / 250 'other' children at n = 6 / 7 / 8.

## E-377 — H-023: the chain gate -> J + S_i = 0 -> tilting -> child = End(T)^op -> derived equivalence reduces to one missing step (library child = Fosse's printed rule, Step 4, computational only) and two matched citations (Fosse 2112.08129v2 Thm 3.1, Keller math/0601185v5 Thm 3.12); S_i = 0 and "T tilting needs only J = 0" proved for gate-admitted steps; hand proofs that b5 and a5 are determined by Cartan + profile, a4 has exactly two isoclasses
*2026-12-09* · **`workshop/rounds/149/theorist.md` (`theorist_rigid.py`, `theorist_si.py`, `theorist_aut.py`, `theorist_keller.py`)** · *workshop round 149, theorist, refereed by skeptic (minor revision, all required items done)*

Scope: gate-admitted steps (default flags) of finite-dimensional kQ/I, any ideal and n, J = 0: Steps 1-3 proved (G3 forces e_i rad e_i = 0; Fosse Thm 4.3 matched at l. 391 needs only J = 0 and no loop at i); Step 4 (library = Fosse's rule) NOT proved, evidence E-345, E-368 only; Step 5 cited; Step 6 cited with the D^b(mod) form UNVERIFIED (Keller number matched by fetch-and-count, `theorist_keller.py`). Rigidity: n = 11 rows b5, a4, a5 only, hand orbit classification (weakest step); a4 non-isomorphism covers all algebra isomorphisms (Q_c has no nontrivial automorphism at a4). Step 1 mostly rediscovers E-369 and E-359.

## E-376 — H-032 / T10 at n = 12, key group of 47, pure-F walks, `refuseNonTilting` on: at depth 6 the 33-class is one component (joined by 2 isomorphic meetings) and the 14-class stays 3 components (6, 6, 2) through depth 7, with 0 cross-SNF joins; with the flag off a pure-F walk first leaves its SNF class at depth 7 (3040500030 and its dual); a memo of the ideal-basis path enumeration makes the walk 2.3x faster (idle machine)
*2026-12-06* · **`workshop/rounds/147/toolsmith.md` (`toolsmith_t10d12.py plan|shard|offshard|onoff|comp 6|7`, `toolsmith_nokey.py`; about 6 CPU-hours in <= 10-min shards)** · *workshop round 147, toolsmith, refereed by skeptic (minor revision, all required items done)*

Scope: n = 12, group of 47 only; library `mutationSearchDepthFirst`, F side only (root and dual), default gate and key guard; all 94 balls at depth 6, the 28 balls of the 14-class (SNF tail 1,1,20) at depth 7; 33-class not run at depth 7; depth 8 not run (one ball > 10 min: OVERNIGHT-sized, 14-class ~16 700 CPU-s predicted, not approved); joins are lower bounds. Depth 6: 192 725 nodes, 160 refusals in 36 balls (0 at depth <= 5, E-361), flag-off re-run of those 36 identical node for node; 0 cross nodes. Depth 7 (14-class): 163 531 keyed nodes, 358 refusals in 20 balls; 18 flag-off balls identical, 2 (3040500030 root, 3050040030 dual side) carry 2 extra nodes each, all 4 cross-SNF (tail (1,1,12) vs the root's (1,1,20); 13 arrows, key kept). 12 un-keyed visits at depth 7 (6 on, 6 off) checked separately: all in class. Power: n = 11 control (500033030) shows 1 cross node off / 0 on; planted joins in ball copies are caught; the 0 cross joins with the flag on are forced by theorem (J = 0 steps), so they test code, not H-032. Library change: `allPathsBetween` memoised inside one `cartanMatrix` call (tests/test_paths_memo.py; 372 n = 12 nodes agree memoised vs not); 2.3x idle, about 1.5x under load. Consequence: F-057's n = 12 crossing used R; this is a pure-F key-guarded crossing at n = 12 (depth 7, flag off), consistent with F-057 (pure F at n = 11), not a new finding. H-032 stays OPEN (14-class: 3 components is a lower bound on classes).

## E-375 — H-033 / T8 on uniserials of N_14(7), 00334403330 and N_17(6): no O-only or K0-mixed uniserial returns to k = ord (= 2 p0), and both ends of nu^k X move at the two D-families' rates, so cohomological width grows linearly to k = m (N_17(6) checked to 1.5 m)
*2026-12-06* · **`workshop/rounds/147/maverick.md` (`maverick_spread.py run|ana`, prereg `maverick_prereg.md`)** · *workshop round 147, maverick, refereed by theorist (minor revision, all required items done)*

Scope: uniserials only; 3 LNAs; k <= m = 126, 70, 72 (N_17(6) also 108); GF(2^31-1) and GF(2) give identical data; one nu code (rounds/135 nu2). Result: 0 of 62, 0 of 37 O-only rows return to k = 2 p0 (O-weak excluded at that k; r145 had only k = p0); all D rows return at k = m. End law: smax(k + p_f) - smax(k) = q_f, smin(k + p_s) - smin(k) = q_s, from some k0 on (62/62 and 37/37 rows; 64/69 on the whole window at N_17(6), the rest after one-step stalls, k0 <= 39; 69/69 on [54, 108]). Rates (p, q): N_14(7) (7, 8), (9, 10); 00334403330 (5, 6), (7, 8); N_17(6) (4, 5), (18, 22). Controls: swapped-rate plant passes 0 mixed rows (0/62, 0/37, 0/69); width-growth detector reports bounded on periodic D rows (weak control). The N_17(6) k <= 72 return row re-observes E-370. Separates D from O-weak at k = 2 p0; does NOT separate D from the slope reading S (no case found where they differ). If the end law persists for all k, O-weak is dead for every k and "set index 18 vs slope index 9" at N_17(6) is bookkeeping (18 = p0, 9 = reduced denominator of 22/18); the rate-per-eigenpiece reading is interpretation, not computed. Script edit after the runs (k0 histogram print in `ana`) disclosed; pre-registration order rests on file times (no commit). H-033 stays OPEN.

## E-374 — H-033 / T8 literature: the two UNVERIFIED sub-steps of step (W) (E-364, E-369) now have numbered sources: dim V(X) = cx X is Pollitz 1912.12009v2 Thm 5.2.4(2) with 4.2.9 and 5.2.1; graded-indecomposable implies completion-indecomposable is Hashimoto-Yang 2306.14523v1 Thm 3.8 (PDF number; arXiv's HTML prints 3.6)
*2026-12-06* · **`workshop/rounds/147/scholar.md` (`scholar_repro.py`, `scholar_chain2.py`, ~17 s)** · *workshop round 147, scholar, refereed by experimentalist (accept)*

Scope: LaTeX and compiled PDFs of Pollitz 1912.12009v2 (Sect. 4.2, 5.2) and Hashimoto-Yang 2306.14523v1; BJ 1509.07828v1 Def. 2.1 and Bergh 0708.3914v1 Thm 3.1 re-read. Avramov-Buchweitz 2000, Auslander-Reiten 1990 and Eisenbud 1980 NOT read (AB's rank = support variety theorem still second-hand; Pollitz proves 5.2.4(1) himself for regular Q, so W2 does not depend on it). Z-graded setting only; W4 and W6 remain own derivations (Eisenbud 1980 Thm 6.1 unread). Not shown: that both axes are carried by graded indecomposable MCM modules (existence half of the two families). Power: 2 planted wrong numbers print NO MATCH, 7 true MATCH (reproduced by the referee: 7 MATCH, 2 NO MATCH, 4 FOUND, 1 MISSING); the R141 tool failed on the true numbers, so `scholar_chain2.py` replaces it. Result: no sub-step of (W) is UNVERIFIED any more; (W) is a derivation from cited theorems plus two own steps.

## E-373 — H-026 / S-1 at n = 17: on the six lone-3 key classes h = 1..6 (head end, key level, whole class) K0 = h; no key-changing move edge has both ends at K >= 1; boundary key changes at h = 1, 2, 3 are E-349's directed `rules` shapes, each x4 per two extra vertices over n = 13, 15, 17
*2026-12-05* · **`workshop/rounds/146/experimentalist.md` lists the commands (`census.py`, `experimentalist_pairs.py`); predictions in `workshop/rounds/146/experimentalist_prediction.md`** · *workshop round 146, experimentalist, refereed by theorist (minor revision, all required items done)*

Scope: n = 17 (odd), lone-3 classes h = 1..6 (402 349 / 167 487 / 122 865 / 92 355 / 74 112 / 65 876 rows, no cap), plus n = 15 h = 1 (83 452 rows); key level, not class level; library moves assumed derived. Predicted before running: K0 = h at h = 2..4 (h = 5, 6 re-check), 0 boundary edges at h = 4..6, boundary shapes at h = 2, 3. **Held.** h = 1 (K0 = 1 and its boundary counts) was observed, not predicted. Boundary counts are move instances (as in E-349): 392 / 1 568 / 6 272 at h = 1 (distinct pairs 264 / 1 056 / 4 224), 16 / 64 / 256 at h = 2, 8 / 32 / 128 at h = 3 (n = 13 / 15 / 17). Referee reproduced all runs and the prefilter exactly at K >= 4; the planted tail-deletion label control tests the counter and the prefilter, not the moves. H-026 stays SUPPORTED (odd n only); the K-law is near-definitional at key level (E-325 (ii)), so no F-entry; tail end and non-lone law remain open. Retire S-1 from dormancy: nothing further is predicted.

## E-372 — H-024 / F-055 at n = 11, one pair: the E-366 (3) "223 plant" is Z_2- and Z_3-equivalent (no mod 2^k or 3^k check separates it); an exact certificate of its NO is that the Phi = -1 eigenlattices (rank 3, det 19, minimum 2 vs 1) are not isometric though in one genus; p = 19 not checked
*2026-12-05* · **`workshop/rounds/146/theorist.md` (scripts `theorist_local.py`, `theorist_eiglat.py`, `theorist_genus.py`, `theorist_jordan.py`; `plant` and `qs` about 9 min if run together)** · *workshop round 146, theorist, refereed by skeptic (minor revision, all 3 required items done)*

Scope: one pair (base 223040030, integer form not a Cartan matrix); local test at p = 2, 3 (Newton-Hensel from memory, weakest point), controls: q_S plant NO (0 solutions mod 3), disguised copy YES. Because ker(Phi+1) = ker(Phi+1)^3, any equivariant Z-congruence restricts to an isometry of the eigenlattices; they are not isometric, so the NO needs neither search nor the 60-digit Gram. The separation is a class-number effect of a rank-3 definite lattice, not a local invariant, and Nikulin is not used. Not settled: the n = 12 group of 140 (its (x+1)^2 forms are identical). N_17(6) side note: the "tau^9 X ~ sigma(X)[2]" mechanism fails K0 for 14 of 14 uniserials (referee corrected 10 of 14); conjectured degree-9 reading with a sign twist, untested on non-uniserials. H-024 stays OPEN.

## E-371 — H-023 / T5: at n = 11, on 11 of the 14 J = 0 steps of E-368 no associative unital End(T) table with the true Cartan matrix and profile differs from the true one except by a diagonal rescaling (vertex H_2 = 0), so no dimension-preserving Groebner-only plant exists there; the 27 associative single-triple ZERO plants (of 536) are all rejected; b5, a4, a5 open
*2026-12-05* · **`workshop/rounds/146/skeptic.md` (scripts `skeptic_*.py`, `skeptic_octa.py`, `skeptic_directed.py`)** · *workshop round 146, skeptic, refereed by toolsmith (minor revision, all 5 required items done)*

Scope: n = 11, the 16 rows of E-368, `Own` engine, F side only; TWIST and ZERO families; lemma needs End(T) directed with End(T_X) = k (checked on all 16 rows), a unital table with untouched identity slots, scalars in the algebraic closure of Q. Two senses of "Groebner-only": relative to `iso_checked` (Cartan, irr, Groebner), 8 associative ZERO plants are rejected by the Groebner step alone (4 on J = 0 rows), so E-368's caveat is exercised; counting the profile, no truth-NO matches the child on the 11 schurian steps. Controls: Groebner rejects a synthetic 4-line cross-ratio algebra (3 of 3); cohomology code prints dimH_Q = 1 on the octahedral poset and twisted copies are NO:groebner. Prior record: schurian rigidity, 0805.1018 Prop 5.7. Consequence: a structural reason (not a search) that E-368's test has no blind spot at those 11 steps; H-023 stays OPEN (b5, a4, a5; cyclic children; n >= 7 non-LNA).

## E-370 — H-033 / F-058: on uniserials, E-364's (D) return set ("p0 divides a maximal cyclotomic index") survives every separating case found (7 LNAs, N_17(6)); "p0 < ord Phi" is false in its first-return form, "two largest indices" is false at N_17(6); (D)'s first-return r-rule fails at N_17(6) (14 uniserials return at tau^18 ~ [4], not [2])
*2026-12-04* · **`.venv/bin/python workshop/rounds/145/maverick_check.py` (reads the committed `maverick_*.out`); K0 scan `workshop/rounds/145/maverick_k0scan.py`; keys `maverick_key.py`** · *workshop round 145, maverick, refereed by theorist (minor revision, all 6 required items done)*

Scope: K0 scan of every LNA with n <= 13 and N_n(r), n = 10..17; nu on uniserials only, at 9 algebras plus the N_16(8) control, GF(2^31-1) (GF(2), GF(65521) at two rows), m per row (N_17(6) to m = 72). Not covered: non-uniserial objects, exhaustive n = 14-17, Fuchsian CI types (no separating case). Result: (1) at the 7 LNAs where p0 < ord but p0 divides no maximal index (15-group at n = 11, 534 and 2870 at n = 12, 13, N_14(7)), all 49 uniserials D predicts return, at D's first (p, r); none of the 259 only-O ones return up to the row's m, so O-strict is false (O-weak only excluded through each m). (2) N_17(6) (chi = Phi_2 Phi_8 Phi_9 Phi_18, no Phi_1, not piecewise hereditary): 4 uniserials with p0 = 4 return, which "two largest indices" forbids. (3) The 14 uniserials with p0 = 18 return at (18, 22), i.e. tau^18 ~ [4], period 4 up to k = 72 (three primes; both nu codes agree on 6 objects); (D) says [2]. Return set is decided by M = {8, 18}, slopes by {8, 9}; the lcm-type repair is excluded (none of 69 uniserials with p0 = 72 returns to k = 72). 0334400 (tame (2,3,5), r = 0) is a retrodiction of tube theory, not evidence. Power: positive controls in the same runs (D-predicted returns seen up to k = m), planted identity nu 108/108 disagreements; exception 00334504030 has no positive control. Pre-registration: addendum 5 cannot be shown to precede its run (written at most 20 s before, or after); the r >= 10 radical-power rows were recomputed after an encoding fix.

## E-369 — H-023 / T5 literature: the chain is four lines plus Fosse Thm 3.1 on Fosse's hypothesis J (+) S_i = 0; S_i = 0 is implied by e_i Lambda e_i = k e_i but is NOT equivalent to it; J = 0 with S_i != 0 occurs on cyclic parents (I = (aba, bab)); R141 derivation superseded; step (W) split into six steps, two UNVERIFIED
*2026-12-04* · **`.venv/bin/python workshop/rounds/145/scholar_repro.py <outdir>` (20 s: 12 MATCH, 6 NO MATCH), `.venv/bin/python workshop/rounds/145/experimentalist_lemma.py 0`, `scholar_c2.py 40 2`** · *workshop round 145, scholar, refereed by experimentalist (minor revision, all 5 required items done)*

Scope: LaTeX of Fosse 2112.08129v2, LMR 2112.15587v2, LdlP math/0611532v1, Bergh-Jorgensen, Bergh, Avramov-Iyengar, Burke-Walker (versions in the file); Eisenbud, Avramov-Buchweitz, Rickard NOT read. Lemma L1 (Hom(P_i^*[1], Lambda) = J (+) S_i, chain maps killed by out-arrows) proved by hand and machine-checked by the referee on 89 vertices, plus 176 more (scholar_c2): 0 mismatches. The claim "exactly when e_i Lambda e_i = k e_i" was false and is withdrawn (counterexample I = (bab); 7 of 89 random vertices). On a cyclic parent Fosse's hypothesis can fail with J = 0; the library is not exposed (E-359 refuses cycles through i). Step (W) of E-364: four of six sub-steps sourced or derived, two UNVERIFIED (dim V = cx; graded indecomposable => completion indecomposable). LdlP Thm 3 (l. 354, Table 3) shows <2,3,11] is not a CI (E-364 already had it; LMR l. 1248 repeats the misfiling). Not run: any library code. Details and proposed texts: `workshop/rounds/145/scholar_h023chain.md`, `scholar_lit.md`.

## E-368 — H-023 / T5: at n = 11, on the 14 J = 0 steps of E-357, the library child is still isomorphic to End(T)^op with End(T) rebuilt on the `Own` ideal engine (no `ap.idealBasis`) and its table checked associative; same on the 12 J = 0 steps of the LNAs 3060000 (n = 9), 40404000 (n = 10); the check has Cartan-level power for dimension-changing errors
*2026-12-04* · **`.venv/bin/python -W ignore workshop/rounds/145/toolsmith_ownendt.py all` (4 s), `... lna 3060000`, `... lna 40404000`, `workshop/rounds/145/toolsmith_coefassoc.py` (26 s)** · *workshop round 145, toolsmith, refereed by skeptic (minor revision, all 3 required items done)*

Scope: n = 11, the 14 J = 0 steps of E-357 (+ 2 J != 0 rows); n = 9, 10 the 12 gate-admitted (all J = 0) vertices of two acyclic monomial LNAs (covered by Fosse Thm 3.1, E-360: a code test, not an open question). Result: ISO 14 of 14, child^op NO on all 14; J and tilting also from `Own`, agreeing; End(T) tables associative (0 failing triples on 16 + 12 rows); Cartan of End(T) = Own(child) = Alg(child) on 16 of 16. This removes E-365's caveat that End(T) came from `ap.idealBasis` for these steps. Power: the 41 same-Cartan wrong children of E-365 still NO; parent-side plants that change a Hom dimension (92 of 94 relation drops, 16 of 16 deleted spanning vectors) are caught at Cartan level only; the referee's 44 dimension-preserving coefficient plants: with the associativity check 27 of 27 non-associative ones are NO (18 NO:assoc, 9 NO:groebner), 4 associative ones are truth-ISO (explicit diagonal rescalings), 8 no-ops, 5 assertion failures. Still true as in E-365: the Groebner step alone never decides a truth-NO; an engine error that keeps every Hom dimension and the associative table is untested. Not covered: cyclic children, non-LNA acyclic parents at n = 7-10, R steps, the E-332 balls.

## E-367 — H-010 / T7: at k = 4, margin 1, the E-343 capped clean cell (8,4)(10,3)+(5,2)(12,3) does not lower the maximum overlap (14 LNAs reached, all overlap >= 2); decided by sharding on the first mutation (one cell, engine count 0 of 16)
*2026-12-02* · **`.venv/bin/python -W ignore workshop/rounds/143/experimentalist_shard.py run 4 "5,2:8,4:10,3:12,3" 0,1,2,3,4,5,6,7,8 --jobs 4 > r1.jsonl` and the same with shards 9..17 into r2.jsonl (4 min 10 s + 5 min 02 s on 4 CPUs), then `merge`; commands in the submission** · *workshop round 143, experimentalist, refereed by toolsmith (minor revision, all 3 required items done)*

Scope: one cell, (8,4)(10,3) with clean bystanders (5,2)(12,3), placed as in E-330/E-343 (min start 7, L = 24), interior, margin 1, single-mutation sequences of length <= 4; the other 8 capped cells, k = 5 and routes leaving the margin-1 window not covered. Result: 14 LNAs reached, minimum overlap 2 (base 2), 0 lowered; E-343's engine count moves from 0 of 15 to 0 of 16 decided clean cells at k = 4, 8 still capped. The cell was too big for one run, not hard: the root has 18 admissible first moves, each shard (42-203 s) is the library's depth-aware DFS from that child; the union equals `localMutationSequences` on this cell at k = 2 (5 = 5 LNAs) and k = 3 (8 = 8). 94% of the time is `mutationIsPossibleAtVertex` (`arrowPaths.isInIdeal`, 17 ms per call); states are almost never revisited, so memoising states would not help. The referee re-ran 10 + 8 shards: identical. Of the 14 rows, none has a run of three containing a (3,3) pair; 5 keep overlap 2 through a gap-1 (3,4) pair (the first draft said otherwise; corrected). Power: the same harness on the non-clean control (8,4)(10,3)(11,3) lowers 2 -> 0 with 4 LNAs lowered, as E-343; no clean control where lowering is true exists, so the NO has harness power only. The 2 h estimate for the 8 other capped cells is extrapolated from this one cell (4 jobs give about 2 effective CPUs). Proposal: run them in one breadth slot, then park T7 unless a proof arrives; what H-010 lacks is a clean cell that lowers, not compute.

## E-366 — H-024 / F-055 at n = 11: the E-356 search finds no NO inside any (SNF, q_S) class of the 57 signature-(10,1) key groups; q_S-planted pairs are caught at 4 more groups (22 of 22); one same-q_S planted integer form (not an algebra) is an exact-enumeration NO; no recorded NO uses Nikulin 1.13.3
*2026-12-02* · **`workshop/rounds/143/skeptic_*.py` (commands in the submission: `skeptic_zphi.py` census, join of the search slices into `skeptic_join11.out`, `skeptic_exact.py` for the exact enumeration, 3 s per pair)** · *workshop round 143, skeptic, refereed by theorist (minor revision; items 1-5 done, item 6 half: exact re-run yes, mod 4/8/3^k local checks next round)*

Scope: n = 11 only. Invariants over all 79 key groups (16 795 LNAs in coarse classes of size >= 2); search over the 57 groups with S of signature (10,1): 60 nontrivial (SNF, q_S) classes plus the trivial one, 42 compared in full, 18 by 60 sampled members each, 2 542 searches (the draft's 2 525 was a `sort -u` artefact), slack 0.5, 0 NO, 0 errors. The 22 groups with singular or other-signature S are outside the domain. (1) Fine invariants (SNF of f^k(Phi) and cofactor per irreducible factor, glue group, SNF plus q-histogram of S on each piece) split nothing in 81 coarse classes but have NO demonstrated power (equal on the n = 12 group-of-140 pair and on the 223 plant, 0 of 438 plants separated); the claim rests on the search. Prior: E-197, E-209. (2) q_S plants: 22 of 22 NO at five groups (bases 303023030, 223040030, 230304000, 230400300, 222230000), the "second planted group" F-055 named missing; at 230400300 and 222230000 the NO is near-trivial (1-7 vectors). (3) One +-1 perturbation of 223040030 is a unimodular integer form (entries -1, NOT a Cartan matrix, no derived-equivalence statement) with the same q_S and fine invariants, Phi_b GL_11(Z)-conjugate to Phi_a and mod-2 equivariant congruences (126), yet no equivariant Z-congruence: float NO at slack 0.5, 5, 30, and exact rational Fincke-Pohst on a 60-digit Gram gives the same 33 / 89 / 64 519 vectors, 0 congruences; the n = 12 group-of-140 pair is an exact NO too; base-vs-itself exact YES. Still not exact: the 60-digit Gram (residual 2e-60, no interval bound). Of 96 same-q_S plants searched, 95 YES, this 1 NO. (4) Confirms E-352: no NO in the record depends on Nikulin 1.13.3; the misstatement that it does stood in six places (corrected in round 143). Power: 3 of 3 unimodular disguises of the plant get YES against themselves, NO against the base.

## E-365 — H-023 / T5: at n = 11, on the 14 J = 0 steps of E-357 (two walks, F side), the library child is isomorphic as an algebra to End(T)^op (gf composition) by a label-preserving isomorphism, certified by Groebner over QQ; 33 same-Cartan planted wrong children say NO, but none needs the Groebner step alone
*2026-12-02* · **`timeout 10m .venv/bin/python -W ignore workshop/rounds/143/toolsmith_endt357.py all 90` (3-4 s), `workshop/rounds/143/toolsmith_torus143.py` (3 s)** · *workshop round 143, toolsmith, refereed by skeptic (minor revision, all 3 required items done)*

Scope: n = 11; the 14 J = 0 steps of E-357 (walk b = dual(303305000) . F6 F11 F7 F11 F7 [F7*] F3 F3 F4 F7, walk a = 303500030 . F1 F1 F4 F3 F1 [F8*]) plus the 2 J != 0 steps as extra rows; F side, acyclic parents and children; label-preserving isomorphism over the algebraic closure of Q; End(T) with slot (x, y) = Hom(T_x, T_y), product "f then g" = End(T)^op in gf composition, the side on which E-258 / E-360 put the child (child^op is NO on all 14, so the side is not ambiguous). Result: ISO 14 of 14 (E-345's engine unchanged); with E-357 (T tilting) and Rickard + generation (E-168) each of the 14 is a derived equivalence parent ~ child. Not covered: other walks, R steps, n != 11, cyclic cases, the general H-023. Power: 33 same-quiver same-Cartan plants on 10 of 14 steps (plus 8 on the 2 J != 0 steps) say NO, each also NO by an independent factorisation-profile invariant; 16 of 16 SWAP plants NO; truth-ISO controls (8 SCALE, 1 non-torus IDENT) ISO. On b9, b10 the child quiver has at most one path per vertex pair (asserted), so the ideal is monomial and Cartan decides: no plant; on a2, a3 the family found none. A Groebner-only NO is NOT exercised at n = 11: every truth-NO plant is also a profile NO, and the referee's 80 coefficient-rescale plants (42 same-Cartan, all torus-ISO, all returned ISO; the other 38 change Cartan) give none either. Caveat: End(T) is built from the library's parent ideal basis (`ap.idealBasis`), cross-checked at dimension level only. The 2 J != 0 steps also give child ~ End^0(T) as algebras (E-181 / E-333, blind to J), not a derived equivalence since T is not tilting there.

## E-364 — H-033 / F-058: no uniserial (indeed no object with nonzero K0 class) of N_16(8) = <2,3,11] can be nu-periodic, so it cannot test H-033; for complete-intersection Fuchsian type the two shift families are tau^{d_i} ~ [2] for the two relation degrees d_i (derived given an unverified step (W); the K0 rule that reads (p, r) is a post-hoc conjecture)
*2026-12-01* · **`.venv/bin/python workshop/rounds/142/theorist_fuchsian.py 30` (7 s), plus the (2,3,7) degree-42 command in the submission (0.3 s)** · *workshop round 142, theorist, refereed by skeptic (minor revision, all 6 required items done)*

Scope: (B) K0 statement: tau^p X ~ X[r] forces Phi^p[X] = (-1)^r [X], for every LNA; (C) N_16(8): Coxeter polynomial irreducible over Q and not cyclotomic, so no periodic object with [X] != 0 (objects with [X] = 0 are NOT covered); this uses neither LMR Conj 5.7 nor the Fuchsian model. (A) is a theorem only given step (W) (support varieties and Eisenbud, cited from memory, UNVERIFIED) for LNAs derived equivalent to stable CM^Z of a codim-2 graded CI: <2,3,10] proved, <2,5,7] and <2,6,6] conditional on LMR Conj 5.7; ring computation to degree 30 (16 triples), degree 42 for (2,3,7). Result: relation degrees are computed, not fitted: <2,3,10] gives 16, 18; <2,5,7] 11, 12; <2,6,6] 10, 12; they reproduce E-355's shift pairs (160/162, 154/156, 70/72). R(2,3,11) has 5 generators and 5 relations (codim 3), not a CI. (D), "a uniserial returns iff its K0 period divides some d_i, at (p0, 1) or (p0, 2) by the sign", was formulated after seeing the six cases: a conjecture. Power: 8 of 8 wrong (p, r) rejected, all by the parity bit of (B) alone (no power on r beyond parity); (D)'s "p0 | d_i" clause is not separated from "returns iff p0 < ord Phi" by any recorded case. Result for H-033: its "one orbit per family" is not implied by (A), and N_16(8) is not a test case. Referee: formula derived not fitted (only (W) unverified); N_16(8) argument sound; the research summary of 2112.15587 (and LMR Thm 6.3(3) itself) files <2,3,11] under complete intersections, which the ring computation contradicts. Predictions registered before the maverick's runs: N_15(7) all return at (7, r) odd; N_14(5) and N_15(8) at least 3 and 2 orbits (both then met, E-362).

## E-363 — H-033 / F-058 prior art: CDIM 2012.11927v4 has no Nakayama/rad^r result; LMR Sec 3-4 give no (p, r) formula; on the five LMR complete-intersection LNAs the two shift families equal tau^{d_i} ~ [2] for the Lenzing-de la Peña Table 2 degrees (retrodiction, data do not separate this from "two largest cyclotomic indices of chi")
*2026-12-01* · **`.venv/bin/python workshop/rounds/142/scholar_degrees.py`** · *workshop round 142, scholar, refereed by toolsmith (minor revision, all 3 required items done)*

Scope: literature only, LaTeX of 2012.11927v4, 2112.15587v2, math/0611532v1; no algebra computed beyond the script's cyclotomic checks. CDIM Thm 1.3 (FCY iff T(A) periodic, finite gl.dim, A/rad A separable) and Thm 4.2 are what F-058 can use; twisted FCY is excluded for LNAs by automorphisms fixing every uniserial. (2,3,10): (16,18); (2,5,7): (11,12); (2,6,6): (10,12), matching 5 of 5 recorded shift pairs; Power: 9 distinct wrong-type tests (not 15) all fail because a wrong degree does not divide 2m, and the rule coincides with "the two largest cyclotomic indices of the Coxeter polynomial" on all 8 two-family algebras, so the data do not pick out the relation-degree reading. N_16(8): Coxeter polynomial irreducible, not cyclotomic (spectral radius 1.106471), so no periodic object with nonzero class; R(2,3,11) is not formally a CI by LdlP Thm 3 ((b) <=> (c)); **LMR Thm 6.3(3) (l. 1417-1423) wrongly lists (2,3,11) as a complete intersection** (checked in the source). Two LdlP misprints flagged (missing +T^8 at l. 1405; "period 72" for (2,3,10) should be 144).

## E-362 — H-033 / F-058: on the uniserials of N_14(5) = <2,6,6] the nu-periodic ones form 2 shift families, (p, r) = (12, 2) and (5, 1), in 3 + 1 nu-orbits; N_15(8) gives (9, 1), (8, 1) in 2 + 1 orbits; N_15(7) gives one family (7, 1) on all 84 uniserials (GF(2^31-1), both nu codes; GF(2) agrees at N_14(5) and N_15(8))
*2026-12-01* · **`.venv/bin/python workshop/rounds/142/maverick_tau.py` (commands in the submission; `maverick_k0.py` for the orbit check)** · *workshop round 142, maverick, refereed by experimentalist (minor revision, both items done)*

Scope: uniserial modules only; non-uniserial periodic objects not examined; N_14(5) at m = 60 (shifts 70/72 as E-347), N_15(8) at m = 144 (and m = 72 at GF(2)), N_15(7) at its sweep; N_15(7) being FCY is not proved. Result: E-355's pattern "each shift family is exactly one periodic nu-orbit" **fails**: N_14(5) has 4 periodic orbits (10 + 5 + 2 uniserials in the (12, 2) family, 1 in (5, 1)), N_15(8) 3, although N_15(8) ~ N_15(3) (LMR Prop 4.1(3)) which had one orbit per family: the number of orbits that uniserials hit is not a derived invariant. The orbits are genuinely distinct by a K0 Coxeter-class check independent of the nu code (referee rebuilt it). The control N_15(7), FCY with one family, gives one, as H-033 predicted. p is the first-return p ((12, 2) for <2,6,6]). The pattern p_1 + p_2 = 17 on three types is recorded as an idea, not a result. Idea, untested: orbits of a family are rows of one ZA_infinity component (LMR Prop 4.3).

## E-361 — T10 / H-032 / F-057: with `refuseNonTilting` on, each SNF class of the n = 11 key group of 72 is one component of the walk graph on isomorphism classes (59-class from depth 4, 13-class at depth 6 once one LNA goes to depth 7), no cross-class pair joined; the refusal removes no in-class node at the 7 depth-6 balls checked; n = 12 group of 47 stays 3 + 3 to depth 5 (F-only library balls)
*2026-11-30* · **`.venv/bin/python workshop/rounds/141/experimentalist_h032.py` (see the submission for the shard commands), `experimentalist_sum.py`** · *workshop round 141, experimentalist, refereed by maverick (minor revision; response did 4 of 5 items, accepted narrowed)*

Scope: n = 11 all 144 balls at depths 3-5, 13-class 26 balls at depth 6, 305500030 both sides at depth 7 (59-class not run at depth 6); n = 12 all 94 balls at depths 3-5; walk = library F-only, key guard on. Join = shared node up to isomorphism, or LNA hit. Result: 59-class 2 components at depth 3, 1 from depth 4; 13-class 4 at depths 3-5, 2 at depth 6, 1 with depth 7; 0 of 767 cross pairs joined. Labelled keys alone give 7 + 4 (undercount, as E-216). The refusal fires 0 times at depth <= 5; at 7 checked depth-6 balls 24 of 27 refusals change the Coxeter key (guard drops them anyway), the other 3 are E-332's cross-class steps, so no in-class node is lost; the other 19 depth-6 balls are not split. Power: the 0-of-767 is forced by theorem (Ladkani, E-308/E-272), so it checks the code, not H-032; the instrument is the crossing detector (finds E-332's node with the flag off) and planted false joins. Link: one component per SNF class gives one congruence class per SNF class via H-024, modulo H-023. H-032 stays OPEN. Not claimed: R moves, depth >= 6 for the 59-class, n = 12 depth >= 6.

## E-360 — T5 / H-023 literature: Fosse 2112.08129v2 Thm 3.1 states "monomial acyclic gate-admitted J = 0 step => child ~ End(T)^op" for the printed rule; Oppermann 1504.02617v1 Thm 1.1 supports End(T) = H_0(kM); Aihara-Iyama 2.32, Keller-Yang 2.10 and DWZ 4.6 do not address it (LaTeX, five sources)
*2026-11-30* · **`.venv/bin/python workshop/rounds/141/scholar_chain.py` (five commands in the submission)** · *workshop round 141, scholar, refereed by theorist (minor revision, all required items done)*

Scope: literature only: 1504.02617v1, 1009.3370v3, 0906.0761v3, 0704.0649v4, 2112.08129v2 in LaTeX, theorem numbers matched (KY main theorem is 3.2); no algebra computed, no proof of Fosse Lemma 5.7 or Oppermann Sect. 8 re-derived. Fosse's hypothesis Hom(P_i^*[1], Lambda) = 0 equals J = 0 for monomial parents with an out-arrow at i (direct argument in rounds/145/scholar_h023chain.md (E-369: Fosse's hypothesis is J (+) S_i = 0; S_i = 0 is implied by, not equivalent to, e_i Lambda e_i = k e_i); a rediscovery of E-208). Residual, not covered by any theorem: that the library's code computes Fosse's printed rule (= H_0(kM)); that is what E-345/E-348 test at n <= 6. Anick and H-031 are not load-bearing for this claim. Power: 5 planted wrong theorem numbers print NO MATCH, 12 true print MATCH; the "not addressed" marks are author-assigned. Consequence: H-023's premise for the monomial acyclic library steps is now cited, with the code-equals-rule step as the single named residual (proof-session target, phase 3).

## E-359 — R-018 / E-329 / E-351 owed code: the gate refuses (False) when a cycle lies upstream of the vertex and `isTiltingAtVertex` also refuses on an illegal relation; 0 over-admissions left on round 127's cyclic monomial families (n <= 8), F-041 joins unchanged at n = 8, 9 (n = 10, 11 by construction plus a sample)
*2026-11-30* · **`.venv/bin/python -W ignore workshop/rounds/141/toolsmith_refusals.py seeds` (and `sweep 4 5 4`, `sweep 5 5 3`, `glue 6 --long`, `count 8`..`11`, `time 9`; see the submission)** · *workshop round 141, toolsmith, refereed by skeptic (accept)*

Scope: code in `mutation.py`, `arrowPaths.py`, `procedure.py`, `search.py` (docstrings); tests `tests/test_gate_refusals.py`, `tests/test_cyclic_warning.py`. Checked against the exact gate on round 127's monomial cyclic parents (n = 4, 5, long glue nL <= 6); non-monomial cyclic algebras not covered. Old over-admissions 201 (gate) and 3 448 (tilting test) are now 0; E-318/E-323 and seeds 514/3277 still refused; F-041 10/10 at n = 8, 7/7 sampled pairs at n = 10; gate cost +1-5 %, test +6-12 %. The referee re-ran all of it, and also compared old and new `lnaMoves.movesFrom` and `localMutationSequences` on every LNA at n <= 6 (up to 4 steps): identical, the refusal never fires (n = 7 4-step run unfinished). Power: E-329's bag and E-351's abd + cd flip True to False; with both refusals off 4 of the 12 tests fail (the submission says 5; referee counted 4). Cost: exact-True steps on cyclic parents are also refused (cost column of Table 1). Consequence: settles R-018's "still owed" item; the gate no longer over-admits above a cycle for monomial parents.

## E-358 — backlog / literature / F-056: the "Happel-Seidel, UNVERIFIED" input D^b(B_n) ~ D^b(kD_n) now has an arXiv-sourced route (Scherotzke 0906.4987v1 Thm 5.7 for Λ(n,n-1) ~ kD_n, n >= 4, with Fosse Cor. 4.6); it still rests on unread primaries (BGS A/B, Happel's book I.5.5/I.5.6, Vossieck 1.1); the owed file for 1310.1907 (v2) is written (n = 4..20 witness checks)
*2026-11-26* · **`.venv/bin/python workshop/rounds/139/scholar_scherotzke.py`, `scholar_isometry.py`, `scholar_shape.py 20`** · *workshop round 139, scholar, refereed by experimentalist (minor revision, answered)*

Scope: Scherotzke 0906.4987v1, 0902.0518 v1-v3, Hubery-Krause 1310.1907v2 read in LaTeX and PDF; K0 shift-parity checks n = 4..14, isometry search n = 4..7, explicit witness n = 4..20 (17 of 17, det -1). Power: shift-parity test refuses 10 of 10 controls; the isometry search refuses 6 of 6 (weak: decided by root count); A_n-type controls are N_n(2), not kA_n itself. Result: the label on F-056 can read "Scherotzke Thm 5.7 + Fosse Cor. 4.6; BGS A/B, Happel I.5.5/I.5.6, Vossieck 1.1 unread" instead of "UNVERIFIED"; [S] in Scherotzke matches 0902.0518 v2/v3 only (in v1 the results are Thm 3.7, Cor. 3.9, Thm 3.15). Third route (Happel 5.12 via Hubery-Krause Thm 7.4) needs k algebraically closed and N_n(n-1) simply connected (not checked in a source). Literature file: `research/literature/1310.1907-categorification-non-crossing-partitions.md`. Not said: F-056's statement is unchanged; E-352's Brüstle-route proof for Λ(n,n-1) ~ kD_n is a second route.

---

## E-357 — H-032 / F-057 / T10: the nine J = 0 steps of the E-332 walk (and five more on the second root) at n = 11 are tilting by a full Hom complex, by own-code Hom(T,T[-1]) and by `isTiltingAtVertex`, 0 disagreements in 140 step evaluations; all three say NO on 22 known non-tilting controls (n = 11; Cartan level for child vs End(T))
*2026-11-26* · **`.venv/bin/python -W ignore workshop/rounds/139/toolsmith_homj0.py all`** · *workshop round 139, toolsmith, refereed by skeptic (accept)*

Scope: E-332's walk dual(303305000) . F6 F11 F7 F11 F7 F7* F3 F3 F4 F7 (9 J = 0 steps) and root 303500030 . F1 F1 F4 F3 F1 F8* (5 J = 0 steps), one vertex, F side, every parent acyclic with legal relations (asserted). Not covered: other walks, R steps, cyclic parents, whether the child IS End(T) (H-023). Power: NO on the walk's J != 0 steps (2), E-316's 19 J != 0 steps (H[-1] = 2, 3, 4), E-080 (1); referee's planted wrong child gave a Cartan mismatch on 9 of 9. Result: F-057's open "Hom check of the nine J = 0 steps" is closed; the result is forced by E-351 and tests code, since the three verdicts compute one quantity. (The author's text says 139 evaluations; the run makes 140.)

---

## E-356 — H-024 / F-055 / T3: independent rebuild of the Phi-equivariant Z-congruence test (own code, no pari, no import) says NO on 19 of 19 q_S-separated pairs and YES (exact integer P) on 19 of 19 controls at n = 9..12, slack 0.5 and 5; verdicts equal E-292's 38 of 38 (n = 9..12)
*2026-11-26* · **`timeout 10m .venv/bin/python -W ignore workshop/rounds/139/theorist_zcong.py 0.5` (and `5`)** · *workshop round 139, theorist, refereed by skeptic (minor revision, answered)*

Scope: the 19 cross pairs and 19 controls of E-292; planted YES pairs 19 of 19. Not covered: lam < 1.5, the group of 140 as one of the 19, interval arithmetic (float majorant). Power: YES side only; the NO side rests on the own q_S certificate (no q_S-independent NO control). Result: verdicts 38 of 38 equal; vector counts equal on 73 of 76 cells (the referee's count), the differences caused by E-269's `maverick_iso140.py:42`, which adds 0.1 to the slack (`int(BOUND*SC) + 10**5`); at slack 0.6 and 5.1 all 76 cells equal. The group of 140 (q_S equal, search only) also gives NO at slack 0.5, 5, 30. F-055's gaps (planted power at a second group, lam < 1.5) are unchanged.

---

## E-355 — H-025 / T3: GF(2) and GF(3) reproduce the uniserial two-shift certificates of 040404000, 45050400, N_14(4), N_14(6) in both nu codes (8 + 8 runs, 0 disagreements); among uniserials each shift family is exactly one periodic nu-orbit, with tau^p ~ [r] for two different (p, r) on six certificate algebras (n = 10-15; non-uniserial objects untested)
*2026-11-25* · **`.venv/bin/python workshop/rounds/138/maverick_tau.py <REL> <m>`; second prime: `workshop/rounds/135/maverick_nu2.py` and `workshop/rounds/134/scholar_uniserial.py --prime p` (`workshop/rounds/138/maverick.md`)** · *workshop round 138, maverick, refereed by toolsmith (minor revision, answered)* · *amended 2026-12-03: "each shift family is exactly one periodic nu-orbit" is retracted, R-019 (E-362)*

Scope: every uniserial of 040404000 (m = 72), 45050400 (84), N_14(4), N_14(6) (132) at GF(2), GF(3), end state at m only; tau-orbit test on uniserials, k <= m, GF(2^31-1), on 050404400 (also m = 48, 72), 040404000, 45050400, N_14(4), N_14(6), N_15(3), control N_11(4). Power: the certificate says one shift on hypersurface controls N_14(3), N_11(4) at both primes; the identity plant is not caught by a second prime (E-347's loophole, cross-code check is the defence); the orbit detector says NO on N_11(4) (7 orbits, one shift). Result: shifts 80/90, 98/108, 154/156, 154/156 at both primes, same returning sets in both codes, so F-058's "second prime for the uniserial-only groups" item is closed. Orbits: two returning orbits per algebra, (p, r) = (8, 2)/(6, 1), (9, 1)/(4, 1), (7, 2)/(6, 1), (11, 2)/(6, 1) twice, (8, 1)/(9, 1); at 050404400 family 1 the first return p = 8 is twice the reduced denominator of 30/24, so (p, r) is not read off E-346. The module AR-sequence route has no case at n = 14-15 and no returning member at n = 10-11. Not said: why two families; non-uniserial objects; the three one-shift groups.

---

## E-354 — H-032 / F-057 / T10: independent rebuild at n = 11: the end node of the recorded 10-step walk is presented by exactly the monomial ideal of LNA 403033030 (closes F-057's open `sameIdeal` item), and own-code Coxeter key, SNF(C + C^T) tails (1,2,4) / (1,2,2) for 500033030 = dual(303305000) / 403033030, the SNF change at step 6 of both recorded walks, and E-318's 72 = 13 + 59 split reproduce
*2026-11-25* · **`.venv/bin/python workshop/rounds/138/experimentalist_f057.py` (`workshop/rounds/138/experimentalist.md`)** · *workshop round 138, experimentalist, refereed by scholar (minor revision, answered)*

Scope: n = 11; the recorded paths only; census of the 16 796 n = 11 LNAs for the key group. Not re-run: the search, J / Hom, n = 12, other roots. Power: planted one-entry Cartan error changes the key (1 of 1); SNF comparator agrees with sympy on 300 of 300 matrices, says "same" on 50 of 50 unimodular congruences, "separated" on E-318's pair. No control whose derived-inequivalence NO is known independently of the Cartan-level chain: every NO rests on E-308 (Ladkani 1001.4765 Lemma 3.5) / E-272 (math/0702060, Grothendieck groups); D_10 = 8 / 4 is the same invariant computed a second way. The "NO does not depend on the walk" point was already made by the E-318 and E-332 referees.

---

## E-353 — H-025 / T3: F-058's FCY size control passes: kA_15/rad^2, kA_14/rad^3 (m = 144) and kA_14/rad^2 (m = 60) return all S, P with one pre-registered shift in both nu codes; at m = 132 only 2 S,P and 3 uniserials of N_14(3) are controlled; the certificate objects of all five n = 14-15 algebras stay no larger than the controls' (n = 14-15)
*2026-11-25* · **`.venv/bin/python workshop/rounds/138/skeptic_orbitsize.py` and `workshop/rounds/134/scholar_two_slopes.py`, `workshop/rounds/135/maverick_nu2.py` (pre-registration `workshop/rounds/138/skeptic_prereg.txt`; `workshop/rounds/138/skeptic.md`)** · *workshop round 138, skeptic, refereed by theorist (minor revision, answered)*

Scope: n = 15 N_15(2), n = 14 N_14(3), N_14(2); all S, P in both codes, uniserials in nu2; GF(2^31-1), GF(2) in nu2 at m = 144 and (N_14(2)) 60; the two codes agree on 4176 and 3888 pairs (m = 144, 132) and 1620 of 1620 (N_14(2), m = 60). Shifts as predicted before running: 126 (N_15(2), 30 of 30), 156 (N_14(3), 28 of 28), 52 (N_14(2) at m = 60, 28 of 28 and 27 of 27); no integer return where the prediction is not an integer. Power: the same harness gives two shifts (160, 162) on N_15(3) in both codes, where NO is true (E-339). Largest non-returning size S_6 of N_15(3), 75 summands; the certificate objects of N_15(3), N_15(8), N_14(4), N_14(6) peak at 10, 4, 7, 5 summands. Not controlled: a full return at m = 132 (none of A_14, A_15, D_14, D_15, N_14(3) returns there; by the Coxeter-number argument, D_n not run), other primes, char 0; nu2's uniserial return compares dimension vectors in one degree, not isomorphism classes (matters for the uniserial-only certificates N_14(4), N_14(6)).

---

## E-352 — backlog / literature: the 2112.15587 summary (l. 127, 235) matches the v2 LaTeX; of the four secondary-only UNVERIFIED primaries only Anick 1982 is load-bearing (H-023, OPEN); Λ(n,n-1) ≃ kD_n proved for all n ≥ 4 (Euler form positive definite, det 4; Brüstle Thm 1.1 + 1.2), checked at n = 4..14
*2026-11-24* · **`.venv/bin/python workshop/rounds/137/scholar_dn.py` (and `scholar_citedeps.py`; `workshop/rounds/137/scholar.md`)** · *workshop round 137, scholar, refereed by maverick (minor revision, answered)*

Scope: LMR 2112.15587v2 and KLM 1203.5505v1 LaTeX; record scan by keyword over FINDINGS, HYPOTHESES, EXPERIMENTS, RETRACTIONS (12 Nikulin, 11 Anick entries); primaries themselves unread. Power: the D_n script refuses N_9(3) (semidefinite) and N_12(3) (not PH) and matches N_7(3), N_8(3) to E, not D (4 of 4 controls). Result: **Nikulin 1979 and BGS retired** (every use is the "would follow" direction; every NO uses that an isometry preserves q_S); **Happel-Seidel retired with a re-derivation note** (table = LMR Thm 4.4, conjecture-free; symmetry = KLM Thm 6.11; Λ(n,n-1) ≃ kD_n as above); **Anick 1982 carried** as "monomial case re-derived in E-240; general case UNVERIFIED" (needed by H-023 only). Side finding: F-044's row "N_9(5) | [2,3,r]" is a copying slip, N_9(5) is [2,3,6] (corrected in place). Literature-file edit: Thm 4.4 non-PH route noted for N_14(4), N_14(6), N_14(5), N_16(8). Owed: Nikulin 1.9.4 numbering unchecked.

---

## E-351 — H-030 / T11: on a finite acyclic quiver with relations that have one source and one target, `isTiltingAtVertex` is exactly the Hom tilting criterion at every vertex (43 972 (algebra, vertex, side) cases, 4 000 random algebras n = 4-7, 0 failures), and with an arrow out of v it implies the gate; E-327's 298 337 of 298 337 is a theorem there

*2026-11-24* · **`timeout 10m .venv/bin/python workshop/rounds/137/theorist_t11.py` (and `theorist_nonuniform.py`; `workshop/rounds/137/theorist.md`)** · *workshop round 137, theorist, refereed by experimentalist (minor revision, answered)*

Scope: proof for any finite acyclic Q and any ideal; the code reading holds only when `arrowPaths.isIllegalRelation` is False (a non-uniform relation abd + cd at v = 3 makes the function return True where Hom says False; the gate says True as well); F side (R = F on the dual). Mostly a rediscovery of E-124, E-128 (L1, L2), E-130, E-171; new are the self-contained proof (acyclicity used once, to kill Hom(Y,Y[-1])) and the code reading. Power: Hom engine says NO on E-080 and YES on abd = acd; a planted Y missing an out-arrow breaks Lemma 1; a planted path-only test disagrees with Hom on 372 cases. Consequence: H-030's over-admissions are exactly "J_i != 0 with no path in J_i" (E-080 shape on seed 7, E-112's circuit on 3277), not a presentation dependence; the gate should not call the test by default (wrong on cyclic quivers, E-329). `isMutable` docstring states the precondition. Not claimed: cyclic quivers; child = End(T) (H-023).

---

## E-350 — H-032 / T10: `refuseNonTilting` costs no in-class node at E-332's n = 11 roots (10 depth-7 F-only walks) only because no in-class key-kept refusal occurs there, but at E-316's 19 n = 9 in-class J != 0 steps it loses 93-180 in-class nodes per depth-4 walk (2 226 in all; the step's own child in 19 of 19); default stays off

*2026-11-24* · **`timeout 10m .venv/bin/python workshop/rounds/137/toolsmith_t10walk.py` (modes and arguments in `workshop/rounds/137/toolsmith.md`; `toolsmith_e316check.py`, `toolsmith_e316lost.py`)** · *workshop round 137, toolsmith, refereed by skeptic (minor revision, answered)*

Scope: (A) n = 11, key group 5, 13-class only, E-332's 7 roots root side plus 3 duals (4 duals not run), depth 7 (8, 9 not run); (B) n = 9 F-010 group, the 19 E-316 steps, depth 4 only; in-class = SNF(C + C^T) and signature. Decision rule pre-registered before running; (B) is a post-hoc extension of "HARMFUL anywhere", made at the referee's request. (A): L_in = 0 and G = 0 at all 10; L_x = 19 and 12 at the two crossing roots; all 23 key-kept refusals (21 distinct children) are cross-class, so (A) cannot detect the realistic loss mode. (B): L_in 93-180 per walk, L_x = G = 0; 1 929 lost nodes via the E-316 step alone, 297 via a second non-tilting step (uncertified). No LNA-to-LNA merge is lost (E-318, E-341). Regressions: F-041 n = 8, 9 unchanged (10 of 10, 52 of 65), E-318/E-323 children reached off and not on, seeds 514/3277 refused. Power: planted in-class loss (5 nodes) caught, L_in = 9; (B) says YES on 19 of 19. Cost +6% at depth 6. Not run: depth 8 (sharded mode `shard`/`merge` added; overnight proposal in the submission, not approved).

---

## E-349 — H-026 / S-1: on five lone-3 key classes not used in E-325 (n = 13 h = 1, 4; n = 15 h = 2, 4, 5; head end, key level) no `rules`/`mut`/`der` move edge with both ends at K >= 1 changes the image key; every key change on the K = 0 / K >= 1 boundary is a directed `rules` rewrite K = 0 -> K = 1 onto a row starting 03 (none in reverse), 392 / 16 / 8 / 0 at n = 13 h = 1..4 and 64 / 32 / 0 / 0 at n = 15 h = 2..5
*2026-11-22* · **`timeout 10m .venv/bin/python workshop/rounds/135/experimentalist_boundary.py` (and `experimentalist_boundary_dir.py`, `experimentalist_bridge.py`, one call per class; full list in `workshop/rounds/135/experimentalist.md`)** · *workshop round 135, experimentalist, refereed by skeptic (minor revision, answered)*

Scope: odd n = 13, 15; lone-3 classes (16 439 / 5 023 / 35 745 / 21 045 / 18 328 rows, whole class, no cap) plus E-325's classes for the boundary census; head end only; library moves assumed derived; nothing at even n, n >= 17, non-lone classes. Power: planted tail-deletion key finds 68 to 4 972 key-changing both-K >= 1 edges per run (head image 0); random relabelling 1 771 to 89 740. The zero is expected to be definitional (E-325 (ii)): a code check on new data, not new mathematics; the 8 / 16 / 32 boundary counts at n = 13 h = 3, 2 and n = 15 h = 3 are already E-325's. New: h = 1, n = 15 h = 2, the zeros at n = 13 h = 4 and n = 15 h = 4, 5, and the direction. Bridge depth: the minority image keys reach at most K0 in every bridge; the majority key reaches the class's largest K in every `der` bridge but not in two small `mut` bridges (n = 13 h = 4, 23 rows; n = 15 h = 4, 123 rows); the referee found these, the original claim was wrong there. H-026 stays SUPPORTED; the K = 0 transit blocker is now a statement on eight classes; class-level form unchanged.

---

## E-348 — H-023 / T5: E-345's child = End(T) isomorphism test returns the proved truth on all 341 planted same-Cartan wrong children (295 monomial on 77 random n <= 6 steps, 46 at one n = 7 four-point modulus step) and on all 978 truth-ISO controls; the NOs come from the Groebner step by construction (plants share quiver and Cartan)
*2026-11-22* · **`timeout 10m .venv/bin/python workshop/rounds/135/skeptic_monoplant.py` (and the modulus-step script; full list in `workshop/rounds/135/skeptic.md`)** · *workshop round 135, skeptic, refereed by theorist (minor revision, answered)*

Scope: E-345's `iso` unchanged; 4 x 400 random steps (seeds 131, 132, 133, 977, n <= 6), complete same-Cartan monomial enumeration (cap 1 000, maximum reached 63 at seed 133; the first run's "cap never reached" was false and withdrawn); one n = 7 parent for the modulus family; not covered: cyclic children, n >= 7 monomial, wrong non-monomial ideals beyond E-345's KILL/SCALE. Power: truth-NO plants 341 of 341 say NO (all by Groebner), truth-ISO controls 978 of 978 ISO (261 distinct permutation plants, 673 non-permutation GL2 images, 44 modulus). Monomial LNA children (272, n = 4-6) have at most one path per vertex pair, so Cartan alone decides there: trivial, no plant exists. Method is E-174/E-186/E-181's; this fills E-345's power line, it does not extend H-023 beyond E-345's scope (H-023 stays OPEN).

---

## E-347 — H-025 / T3: a second, independent nu (termwise nu + cone replacement, no bimodule resolution) reproduces E-346 at n = 14-15 object by object (N_15(3), N_15(8) at m = 144; N_14(5) at m = 60; all uniserials of N_14(4), N_14(6) at m = 132: 6600 and 9108 pairs, 0 disagreements), so E-346's one-implementation blocker is removed over GF(2^31-1) and GF(2)
*2026-11-22* · **`timeout 10m .venv/bin/python workshop/rounds/135/maverick_nu2.py` (with `maverick_compare.py`, `maverick_r135resp.out`; arguments in `workshop/rounds/135/maverick.md`)** · *workshop round 135, maverick, refereed by scholar (minor revision, answered)*

Scope: E-346's eight algebras and six controls at E-346's m; all simples/projectives (uniserials for N_14(4), N_14(6)); GF(2^31-1) everywhere, GF(2) on N_15(3), N_14(5), N_14(4), N_14(6), GF(1000003)/GF(3) on certificate objects only; char 0 by E-346's base-change argument (not re-checked); the codes share only the Kupisch series and the cohomology-dimension convention. Power: hypersurface N_14(3), N_11(4) return with one shift (FCY truth); identity as wrong nu passes internal asserts and gives a false "consistent with FCY", caught by the comparator (648 of 648 mismatches) and by the Serre check; wrong injectives and non-functorial scalars fail module-map or d^2 = 0 asserts. The Serre check alone cannot exclude a dimension-preserving error: the agreement of two independent codes does. Consequence: H-025's remaining blocker is gone; CONFIRMED proposed for the conference-136 ledger.

---

## E-344 — H-032 / T10: at E-332's two n = 11 crossing roots (F-only, depth 6) `refuseNonTilting`'s 3 key-kept refusals (2 algebras up to isomorphism: the two at 303500030 differ by the vertex swap 1 <-> 3) all sit at step 6, and F-only walks of depth 3 (referee: 4) from the refused children reach 0 in-class nodes outside the root's default ball (472 / 1 706 cross-class nodes; 0 key-kept non-tilting steps among 836 / 3 239 admitted downstream): the step-6 refusals cost 0 in-class nodes to depth 6 + 3 (6 + 4), an upper bound; refusals at steps 7-9 and the other 5 E-332 roots not examined
*2026-11-21* · **`timeout 10m .venv/bin/python -W ignore workshop/rounds/134/toolsmith_downstream.py 303500030 root 3 2` (and `303305000 dual 3 2`, `toolsmith_iso.py 303500030 root`; `workshop/rounds/134/toolsmith.md`)** · *workshop round 134, toolsmith, refereed by skeptic (minor revision, answered); answers the revision of E-341*

Scope: n = 11 library F-only walks, key guard on, option off downstream; unit = labelled nodes in the root's SNF(C + C^T) class and signature not in the default depth-6 ball (an upper bound on loss: other routes and order effects ignored). Power: the key-kept non-tilting step counter says YES on the root balls (3 refusals, round 133) and 0 downstream; the tilting-child control (4 in-class children of tilting step-6 steps: 49, 38, 80, 85 in-class outside-ball nodes) tests only reachability and labelling, not re-entry. No planted in-class loss through a refused step exists. Cites E-323 (50 of 50 key-kept J != 0 steps change SNF(S), no gate-admitted way back): this extends it to depth 3-4 on 3 step-6 refusals. The depth-4 counts (591 vs 592 nodes for the two isomorphic children) are a labelled-DFS order effect. Option default stays off; cost on non-thin balls beyond these 2 roots still unmeasured.

---

## E-345 — H-023 / T5: on n <= 6 acyclic parents (all LNAs n = 4-6 and duals, 342 steps; 284 random acyclic gate-admitted steps, seeds 131-133, 977) the library child is isomorphic, label-preserving over the algebraic closure of Q, to End(T) of the Okuyama-Rickard complex at every decided J = 0 step (587 of 587; 5 undecided at the 90 s Groebner cap), and Hom(T,T[-1]) = J at all 598 steps with an acyclic child
*2026-11-21* · **`timeout 10m .venv/bin/python -W ignore workshop/rounds/134/theorist_endt.py lna 6` (and `controls`, `rand 80 131 6`, `rand 40 977 6`, `undecided 1`, `theorist_audit.py`, `theorist_parcheck.py`; `workshop/rounds/134/theorist.md`)** · *workshop round 134, theorist, refereed by skeptic (minor revision, answered)*

Scope: n = 4-6, acyclic parents and children (1 cyclic child skipped; 27 no-child steps uncovered); F side only (R by duals); random sample at most 2 parallel arrows, at most 3 relations. Method = E-167/E-174/E-177/E-186 (Groebner + Rabinowitsch), not new; new are the parents, independent code, and Hom(T,T[+-1]) = 0 at all J = 0 steps with J = Hom(T,T[-1]) at all 6 J != 0 steps (E-181's J-blindness confirmed at algebra level). So for these steps H-023's conclusion follows from Rickard + generation (E-168) without Oppermann Thm 1.1 (E-193/E-256/E-273 route bypassed, not superseded). Power: 112 planted KILL children with the same Cartan matrix say NO; 39 KILL are ISO (Groebner verdicts; 25 of 32 parallel-KILL ISO are also a change of arrows, valid only when the kept letter occurs in no other relation term; **the referee's seed-977 parallel KILL is a proved NO by a rank argument**, and the `parallel_pair` docstring is wrong in the same way); SCALE 168 of 169 ISO (the one NO is a dimension change). Not claimed: n >= 7, cyclic parents/children, J = 0 being needed for ISO. H-023 stays OPEN (n <= 6 instance only).

---

## E-346 — H-025 / T3: kA_15/rad^3, kA_15/rad^8 and kA_14/rad^5 (and N_14(4), N_14(6), three of the six n = 10-11 groups of E-245/E-246 on uniserial modules) are not fractionally Calabi-Yau, by a finite exact certificate: two different shifts of nu^m on two objects at one m (kA_15/rad^3, m = 144: nu^m S_5 ~ S_5[160], nu^m P_2 ~ P_2[162]); GF(2), GF(3), GF(1000003), GF(2^31-1) and every field of characteristic 0 (base change from Z); one implementation of nu at n = 14-15
*2026-11-21* · **`timeout 10m .venv/bin/python workshop/rounds/134/scholar_two_slopes.py 3333333333330 144` (and `scholar_simple_nu.py`, `scholar_uniserial.py`, `scholar_prime.py`, `scholar_nu_order.py`; `workshop/rounds/134/scholar.md`)** · *workshop round 134, scholar, refereed by maverick (minor revision, answered)*

Scope: N_15(3), N_15(8), N_14(4), N_14(5), N_14(6) (simples/projectives, all uniserials for N_14(4), N_14(6)); on uniserials 050404400, 040404000, 45050400 (n = 10-11) not FCY, while 34504030, 50505000, 334504030 give one shift only (no conclusion, growth extrapolated). If nu^a ~ [b] then 160a = 144b = 162a, impossible; so the certificate needs no Fuchsian input and removes E-339's blocker, pending a second implementation of nu at n = 14-15 (at n = 11 the referee's bar method agrees object by object; 4 primes agree). Also: total cohomology of nu^m S_l on the 15 simples of N_15(3) is exactly linear (13 of 15 at m = 144, 288, 432). Power: 4 of 4 hypersurface controls (N_14(3), N_11(4), N_12(4), N_13(6)) return one shift h + 2; planted bimodule-resolution error blows up the control. The K0 check sees terms only. Referee's base-change argument (Z-free complexes, universal coefficients) gives characteristic 0 from one prime. Not claimed: other primes, why two nu-orbit families exist (ratios 10/9, 9/8, ...). H-025 stays SUPPORTED, not CONFIRMED: blocker is the second implementation of nu at n = 14-15. Literature correction applied to literature/2112.15587 (Thm 6.3(3), the (2,3,10) case proved by Prop 3.5 + Prop 4.1(2),(3), v2 source l. 1516).

---

## E-343 — H-010 / T7: no clean interior (8,4)(10,3) cell lowers the maximum overlap, on the engine at k = 4 (0 of 15 decided cells, 9 more capped and undecided) or under doubles + `VERIFIED_MOVES` (+ the referee's free moves at W = 13) at any length with rows confined to bands W = 13, 14 (0 of 5 390 and 0 of 17 738 clean cells); the only overlap-2 control that lowers is non-clean (the (11,3) bystander, a gap-1 (3,3) pair, 2 -> 0), so E-330's null for (8,4)(10,3) has harness power but no clean control
*2026-11-20* · **`timeout 10m .venv/bin/python workshop/rounds/133/experimentalist_band.py 13 2` (and `14 2`, `experimentalist_reach.py 13 2`, `experimentalist_runpair.py 13 2 [--reach]`, `experimentalist_cox.py band 9 2`, `experimentalist_pick.py pick 20 133`, E-330 harness `workshop/rounds/127/experimentalist_gap2fix.py` for the engine cells; full list in `workshop/rounds/133/experimentalist.md`)** · *workshop round 133, experimentalist, refereed by maverick (minor revision, answered)*

Scope: pair (8,4)(10,3) only; interior, margin 1, k = 4 single-mutation sequences; engine on 8 one-bystander and 16 two-bystander clean cells (9 capped at ~560 s, undecided); closure = `doubleMutation.rewritesOf` + `lnaMoves.VERIFIED_MOVES` at any length with relations kept in a band of W = 13 / 14 vertices (routes leaving the band, single-mutation routes outside the rule table not covered); free-move closure at W = 13 only; k = 5 not run. In those bands an overlap-2 row reaches overlap <= 1 only if its longest run of overlap->=2-linked relations has exactly three members and contains a gap-1 (3,3) pair (8 171 of 10 748 rows at W = 13, 24 382 of 34 646 at W = 14; 0 elsewhere); this is mostly the rule table (20 of 414 rules lower overlap 2, all with a (3,3) pair) and F-022's run-of-three mechanism (cf. E-152, E-230, E-241, E-271); new is reachability: clean cells reach 735 such rows (W = 13), none lowers. Power: (11,3) non-clean control lowers 2 -> 0 at k = 4 (69 s); E-336's (8,5)(10,4)+(13,2) 3 -> 2 and +(14,2) stays 3; no clean overlap-2 YES control exists in the bands. Coxeter obstruction at L = 13: 6 of 40 clean cells outside S_13, the rest decide nothing. Consequence: E-330's null for (8,4)(10,3) stays without a clean control; H-010 unchanged (SUPPORTED). Open: proof that clean orbits avoid the lowering rows (theorist); the 9 capped cells and k = 5 are overnight-sized.

---

## E-342 — H-017 / T6: H-017b's registered per-LNA key test (about 15 duality units, mean statistic) detects only shifts of 1.5 SD or more at n = 10 (0.95 at 1.5 SD, N = 23) and 1.0 SD at n = 11; an E-303-scale offset (0.17 SD) needs an essentially complete n = 11 census (power 0.74 at 0.17, 0.87 at 0.20 SD, 1 361 units, about 130 CPU-hours from one timed unit), and in that census an unlisted relation-length feature reads as a "key effect" (rate 0.99 at 20% of the response variance); proposal to close H-017b's key form without a run
*2026-11-20* · **`timeout 10m .venv/bin/python workshop/rounds/133/skeptic_census.py census 11` (and `census 10`, `confound`, `n9`; `skeptic_h017b.py`; full list in `workshop/rounds/133/skeptic.md`; outputs `skeptic_census1{0,1}.txt`, `skeptic_confound1{0,1}.txt`, `skeptic_power1{0,1}.txt`)** · *workshop round 133, skeptic, refereed by theorist (minor revision, answered)*

Scope: power simulation of the registered statistic on the real key and LNA-feature tables at n = 10 (140 duality units) and n = 11 (1 361 units); planted effects synthetic (Gaussian per-unit noise); real defect data only at n = 9 (E-283, 6 units) and 3 n = 10 probe units; one n = 11 walk timed (344 s). No n = 10/11 census run. At n = 10 even all 140 units give 0.17 power at 0.17 SD. The 0.17 SD is a unit mean offset with SE about 1.1 SD, not E-303's effect size; a mean statistic is blind to E-303's shape effect. Power: planted key-independent shift (truth NO) rejects 0.01-0.06; unlisted-feature control nominal at n = 10 sampled designs when the feature explains <= 50% of the response. The earlier claim "cannot be met at n <= 11" was withdrawn after the referee's census (cost, not statistics). Prior concession: rounds/119/maverick.md ("LARGE effect only"). H-017 stays OPEN on its main statement (minimum defect >= 1); T6 is proposed for closing at the next conference ledger.

---

## E-341 — H-032 / T10: `refuseNonTilting=True` on E-332's two n = 11 depth-6 library walks refuses 3 key-kept steps (of 39 d >= 2 key-kept steps, 8 727 admitted), all at step 6, the depth horizon, and all three children are cross-class; this run cannot detect a lost join; the n = 9 merges walks are vacuous (0 of 7 262 steps with d >= 2) -- revised in E-344
*2026-11-20* · **`timeout 10m .venv/bin/python -W ignore workshop/rounds/133/toolsmith_dcount.py control` (and `lib 11 6 303500030`, `lib 11 6 303305000 dual`, `nodes 11 6 303500030`, `lib 9 5 <member> root|rdual`, `paths`; `workshop/rounds/133/toolsmith.md`)** · *workshop round 133, toolsmith, refereed by skeptic (major revision; recorded as a run, not a finding)*

Scope: n = 11 library F-only walks from 303500030 and dual(303305000), depth 6; n = 9 `merges.py` members, depth 5; 22 recorded mixed paths (path level, 280 steps; 20 of 20 joins have the same LNA at both ends, so no loss test). Pre-registered threshold (written before the run): YES if >= 1 in-class loss, NO if 0 and >= 1 non-vacuous step. Referee re-run: at depth 5 neither root has a non-tilting step, so all refusals sit at the horizon and cost only their own leaf; both balls reach one LNA (the root). So "0 in-class nodes lost" is forced by the depth cut and the run says nothing on joins. Power: planted E-318 step refused (d = 2, 8 -> 7 nodes); no in-class loss control. "Refused key-kept steps leave the SNF(S) class" repeats E-323 (50 of 50). Counts kept: d >= 2 steps 40 / 3 / 0, 36 of 38 non-vacuous steps at 303500030 are tilting. The option costs no extra time (198 vs 198 s). Revision due: downstream depth-3 walks from the 3 refused children.

---

## E-340 — T5 / R-candidate "the gate decides tilting": on cyclic monomial walk parents from random acyclic roots (n = 5-8, depth 2-3, 600 roots, 18 145 (side, vertex) rows) the library gate over-admits 39 times (34 at n = 5, 4 at n = 6, 1 at n = 7), each Hom-verified non-tilting against the exact gate; only 1 row (n = 5, 'up') is a step with a repo result that E-310 (15) claimed correct; no LNA-rooted F/R walk checked (n = 6 depth <= 5, n = 7 depth <= 4, n = 8 depth <= 2) ever reaches a cyclic node, and `mutationSearchDepthFirst` never expands one (search.py:446)
*2026-11-18* · **`timeout 10m .venv/bin/python -W ignore workshop/rounds/131/maverick_gatehom.py rand 5 100 3 4` (and `controls`, `walk N D`, `nog`, `libcount`, other `rand` seeds; reproduction list in `workshop/rounds/131/maverick.md`, outputs `maverick_gatehom_*.out`)** · *workshop round 131, maverick, refereed by toolsmith (minor revision, answered)*

Scope: monomial cyclic nodes only (non-monomial skipped: 1 320 of 3 344 cyclic nodes); rows not deduplicated across 7 seeded runs; 6 018 gate-admitted steps on cyclic parents were refused by the procedure (`CyclicDescendantsError`) and give no child, so the "LNAM only" sample is a lower bound; LNA-walk conclusions only at the n and depths above. Power: planted E-329 bag and a simple-seed variant, gate != Hom on 2 of 2; the cycle detector fires on 3 344 cyclic nodes from random roots; exact gate agrees with Hom on all 18 280 rows. Consequence: E-310 (15)'s cyclic-parent clause is false for the library functions (R-candidate, to be written at conference 132 at library scope); not shown for any LNA walk. The witness parent is only ever a leaf of the library walk.

---

## E-339 — H-025 / T3: no paper found states "Phi periodic => FCY" or its negation, but kA_15/rad^3 and kA_15/rad^8 (Phi of order 144, Fuchsian type <2,3,10] by Lenzing-Meltzer-Ruan 2112.15587v2 Thm 6.3(3), proved without Conj 5.7) lie in a class whose singularity R(2,3,10) is a non-hypersurface complete intersection, and an argument (Serre functor (a)[1], Tate-Gulliksen) shows they are not fractionally Calabi-Yau at functor level; a proof-level instance of H-025 at n = 15
*2026-11-18* · **literature + `workshop/rounds/131/scholar_lmr.py`, `scholar_rank.py`, `scholar_fuchsian.py`; full list in `workshop/rounds/131/scholar.md`** · *workshop round 131, scholar, refereed by skeptic (minor revision, answered)*

Scope: arXiv title/abstract queries (33 e-prints), 4 read in LaTeX at the statements cited (LdlP math/0611532v1, LMR 2112.15587v2, Lenzing 1909.10362v1, Iyama-Takahashi 1012.5954v2 Cor 2.5), theorem numbers matched in source; the non-FCY step is the scholar's own argument, checked by the referee (not published); base change from the algebraic closure added; twisted FCY not covered; n = 14 Coxeter scan stopped at the limit; the record's n = 10-12 groups are not of genus-0 Fuchsian type at n <= 13, so E-245/E-246 are untouched. Power: Coxeter scan control, 14 of 14 true pairs equal, planted wrong pair reported DIFFERENT; hypersurface controls 4 of 4 FCY. Correction to the record: literature/2112.15587 calls Thm 6.3(3) conditional on Conj 5.7; the (2,3,10) case is proved outright. A blind periodic-not-FCY search is not worth running.

---

## E-338 — T10 / T5: at a gate-admitted vertex v every i with dim e_i A e_v <= 1 has J_i = 0 (any field, any relations; E-128 L1, a rediscovery); with all such dims <= 1 and I admissible every nonzero path into v is vertex-simple, so the library's simple-path gate is the exact gate there even on cyclic quivers (new); J != 0 at an admitted step needs dim e_i A e_v >= 2 and a non-monomial piece of I (E-080 / E-318 shape; checked per row, 29 of 29 and 92 of 92)
*2026-11-18* · **`timeout 10m .venv/bin/python -W ignore workshop/rounds/131/theorist_dcheck.py rows 2000 7` (also `theorist_thin.py`, `theorist_thincyc.py`, `theorist_dcheck.py bag`; list in `workshop/rounds/131/theorist.md`)** · *workshop round 131, theorist, refereed by experimentalist (minor revision, answered)*

Scope: proof for any finite-dimensional A = kQ/I, part (c) also needs R nilpotent mod I (a separate hypothesis: finite dimension plus I in R^2 does not give it, k[x]/(x^2 - x^3)); computations on 600 + 600 random acyclic algebras on 4-7 vertices, 600 random cyclic monomial algebras on 3-5 vertices, 13 F-041 balls (all step quivers acyclic); non-monomial cyclic algebras not computed; thin steps are tilting but being a derived equivalence still rests on H-023. Power: a planted failure for each dropped hypothesis (E-080 square d = 2; the dropped gate; 380 thick cyclic vertices with a non-simple path); E-329's bag has d_5 = 2 and a non-simple refusing path. Explains E-337: the thin F-041 balls cannot contain a J != 0 step.

---

## E-335 — H-029 / T4: at widths 8-9 (lengths w+1..w+4) the class-B first-step delta is one value per rule, equal to the rule's isolated value (106 of 106 rules, 2 332 matches, incl. 300 matches with outside context within 1 vertex of s0); widths 5-7 at lengths <= w+3; the registered cross-width falsifier passes with no power
*2026-11-17* · **`.venv/bin/python -W ignore workshop/rounds/130/skeptic_h029.py 8,9 2 200` (and `8 3 100`, `9 3 100`, `skeptic_h029pad.py 10 1`, `skeptic_near.py`; outputs `skeptic_h029*.out`, `skeptic_near_w*.out`)** · *workshop round 130, skeptic, refereed by scholar (minor revision, answered)*

Scope: floating class-B rules (notLNA at step 1; not E-266's step-2 rules) of `lnaMoves.VERIFIED_MOVES`, widths 5-7 at lengths <= w+3, widths 8-9 at lengths <= w+4 (94 and 12 rules); relation counts from the engine only (not re-checked as dim I - dim(JI+IJ)); widths >= 10 not per rule. Power: shuffled labels keep at most 1 of 94 / 12 rules constant (observed 94 / 12); the planted wrong delta (59 of 59, 7 of 7) checks the counting code only; the registered cross-width test (table at widths <= 7 predicts 8-9) passes 7 of 7 but a shuffled table also gets 7 of 7, so it has no power. The per-rule test replaces it (pre-registered in the script docstring). Near-s0 audit: width 8, 240 matches on 48 of 94 rules with an outside relation within 1 vertex of s0, none differs from the isolated value (the other 46 rules never see context closer than 2); width 9, 60 matches on all 12 rules, none differs. Consequence: H-029 SUPPORTED at this scope; T4 closes as a rule-table thread; a proof that the first step is local is not given (Fosse 2112.08129's rewrite is only a lead).

## E-336 — H-010 / T7: an interior start-gap-2 control exists for (8,5)(10,4) (one bystander, (13,2) or (12,3), lowers the maximum overlap 3 -> 2 at k = 4, margin 1; (14,2) does not), so E-330's null for that shape has power; for the overlap-2 shape (8,4)(10,3) no control was found (0 of 91 + 1242 non-vacuous screened cells), so E-330's other two cells still have none
*2026-11-17* · **`timeout 10m .venv/bin/python -W ignore workshop/rounds/130/experimentalist_screen.py` and `experimentalist_vacuity.py` (engine cells in `experimentalist_engine_out.txt`, screen in `experimentalist_screen_out.txt`)** · *workshop round 130, experimentalist, refereed by theorist (minor revision, answered)*

Scope: pairs (8,a)(10,b), a, b <= 7, interior (min start >= 7, ends >= 7 away), margin 1; engine (E-330 harness) 8 cells at k = 4, 2 at k = 5 (one capped at 585 s, undecided); screen = closure under `doubleMutation.rewritesOf` only (misses single-mutation sequences), one vertex longer than the engine's quiver, depth <= 4 (one bystander) and <= 5 (two). Counts are of non-vacuous cells (1150 of 1600 and 1212 of 2454 cells are vacuous; (8,3)(10,b), b >= 3, vacuous throughout). Power: YES side 3 of 3 screen hits re-run on the engine lower; the screen lowers 30 of 281 non-vacuous overlap >= 3 cells at depth 3 (46 of 281 at depth 4) against 0 of 91 at overlap 2 (power for double mutations only). Consequence: amends E-330 (power for (8,5)(10,4) only); no theorem; H-010 stays SUPPORTED.

## E-337 — H-032 / T10 (F-041): at n = 10 and 11, depth 3 + 3 with duals, `refuseNonTilting=True` reaches the same quivers as the default in all 3 634 balls of every F-041 pair, so no join and no class merge is lost (206 of 304 and 924 of 1 513 joined; 204 -> 113 and 609 -> 288 classes, depth-3 upper bounds); because the balls are thin (0 of 172 047 counted steps has dim e_i A e_v >= 2), not because the option was tested where it could fire
*2026-11-17* · **`timeout 10m .venv/bin/python -W ignore workshop/rounds/130/toolsmith_f041refuse.py run <n> ...` (also `control`, `summary`, `toolsmith_f041calls.py`; per-pair rows `toolsmith_f041refuse_{10,11}.tsv`, `toolsmith_f041calls.tsv`)** · *workshop round 130, toolsmith, refereed by maverick (minor revision, answered)*

Scope: all F-041 pairs (n = 10: 304, n = 11: 1 513), depth 3 per side, alsoDual, key guard on; option on everywhere, default re-walked directly on 159 + 12 pairs, inferred elsewhere by the exact shortcut (no refusal counted); `isTiltingAtVertex` calls counted on all n = 10 balls (162 902) and the 12 direct n = 11 pairs (9 145), 0 False; the rest of n = 11 not counted. Not covered: depth >= 4 (E-332's crossing is at depth 6), mixed F/R walks (E-316's 19 joins), `merges.py`. Power: the E-318 control (library `meetingPoints`: 1 meeting by default, 0 with the option) shows the wiring, but its refused step has dim e_i A e_v = 2 and no counted ball step has; the null says "thin balls". n = 10 repeats E-321 / E-323 (6); the n = 11 row is new. Code: `quiversReachedFrom` and `meetingPoints` take `refuseNonTilting` (default off); test added. Answers round-129 question 1 at depth 3: flipping the default costs no F-041 join at n = 8-11.

## E-332 — H-032 / T10 (R-017): a pure-F key-guarded walk crosses derived classes at n = 11 (key group 5, 13-class -> 59-class value): dual(303305000) -> 403033030 in 10 right mutations, one a key-kept J != 0 step with SNF(S) (1,2,4) -> (1,2,2) at depth 6; `mutationSearchDepthFirst` (defaults) reaches the crossing, `refuseNonTilting=True` removes it (2 of 2 roots); the E-327-round "3 edges with no R inverse" are an ideal-vs-generator artefact (0 of 3 135 J = 0 F edges lack an inverse, 55 inverted only up to equal ideals)
*2026-11-16* · **`timeout 10m .venv/bin/python -W ignore workshop/rounds/129/maverick_libwalk.py 11 6 303500030` (also `maverick_inv.py` modes cls, walk, jx, inv, diag, idealctrl; outputs `maverick_inv_out.txt`; reproduction list in `workshop/rounds/129/maverick.md`)** · *workshop round 129, maverick, refereed by skeptic (accept)*

Scope: n = 11 group 5 13-class, one LNA per duality orbit (7 roots), F-only to depth 6; n = 12 14-class 7 roots depth 5 (0 J != 0); edge inversion on 4 balls (3 135 edges); depth >= 7 and other groups not run. Power: the unchanged `fwd` detector fires on the 4 known n = 7 depth-8 J != 0 steps of E-204 (4 of 4); `refuseNonTilting` removes the crossing; iso detector recovers 12 of 12 known parents; ideal test 6 of 6 planted cases. The referee replayed the 10-step walk with independent Cartan/SNF code (Q-rank, flint; own Coxeter polynomial): SNF(S) tail (1,2,4) x5 then (1,2,2), Coxeter polynomial unchanged, end quiver is the LNA 403033030; both quivers acyclic so the SNF certificate does not depend on J. Result: E-323 (4) "every crossing contains an R move" is true of its list but not general; the pure-F crossing is the first at n >= 8, the first pure-F LNA-to-LNA cross-class join. Not claimed: that depth-aware DFS with `Visited` visits 403033030 at depth 10; completeness of any search. E-331 stands (n = 12, depth 5). Possibly the same artefact as E-149's 154 lost edges (untested).

## E-333 — T10 mechanism: on all 50 of E-323's key-kept J != 0 steps (n = 11, 12; 25 F, 25 R) an independent Hom-complex computation gives an irreducible, non-tilting silting mutation with dim Hom(T,T[-1]) = J (1 on 48, 2 on the F3 step at 0040033030 and its dual) and Cartan(End^0 T) = Cartan(child) up to permutation (50 of 50); the equivalence "J != 0 <=> vertex silting mutation not tilting" is already E-130 / E-171 (acyclic parents)
*2026-11-16* · **`.venv/bin/python -W ignore workshop/rounds/129/theorist_jsilt.py all`** (4 s; `theorist_jsilt.out`) · *workshop round 129, theorist, refereed by experimentalist (accept)*

Scope: acyclic parent with admissible ideal, one vertex; the 50 recorded steps from `workshop/rounds/125/toolsmith_jxclass_out.jsonl`, 2 replayed walks, 4 hand controls, 3 planted errors; Cartan level only for child vs End(T); cyclic parents not covered (E-329). Referee's extra run: 0 failures on 7 500 other walk steps n = 8-12. Power: E-080 gives NO (H[-1] = 1), abd = acd and 6 J = 0 steps give YES, planted non-approximations caught (H[1] = 1, 2), planted wrong child gives a Cartan mismatch. The E-328 certificate was not run (needs the full list of indecomposables) and is not needed. **Correction to the round-128 agenda:** "option-on `refuseNonTilting` walks cannot leave a class" rests on H-023 (J = 0 => child = End(T)), not on AI + E-327; non-tilting does not mean out of class (E-316: 19 J != 0 steps stay in class).

## E-334 — T10 / E-323 blocker: the E-323 F3 step at 0040033030·F3 R9 F3 is non-tilting at Hom level (Hom(T,T[-1]) = 2; moduli 2, 7, 101, 32003); the pair 0040033030 / 0400330030 is separated by 15 (f, p) Phi-conjugacy ranks of 126 computed, all at eigenvalue 1 mod 3 and mod 5 and all through the same necessity chain as SNF(S) (one, (x-1)^2 at p = 3, is finer than SNF(S)); the NO needs only the sourced chain E-308 / E-272, not Nikulin 1.13.3
*2026-11-16* · **`timeout 10m .venv/bin/python -W ignore workshop/rounds/129/skeptic_hom323.py` and `skeptic_inv323.py`** (3 s, 5 s) · *workshop round 129, skeptic, refereed by toolsmith (minor revision, answered)*

Scope: n = 12, the one E-323 site (35 gate-admitted steps at root and P: J, injectivity and Hom agree on all) and E-318's n = 11 pair as cross-check; Cartan matrix of End(T) from Hom dimensions, not algebra iso; the other 49 crossing steps not checked here (E-333 covers them). Power: Hom test NO on E-080, YES on abd = acd and 33 J = 0 steps; invariants YES on 5 of 5 tilting steps and 10 of 10 GL_12(Z) congruences; no NO-power independent of the necessity chain. The separation survives either C / C^T convention. The independent SNF/Cartan replay of the E-332 crossing (round 129 referee) is a second route for n = 11 that does not use J. "No non-Cartan invariant exists here" is the author's opinion, not a result.

## E-329 — H-023 / T5, monomial cyclic parents, n <= 8, capped families: no gate-admitted step has a loop at i; on 12 136 admitted steps (4 343 with a cycle reaching i; 1 949 A^op, none with the cycle reaching i) (LF), (H1w), (H3) and H(I) = 0 hold; the library gate and `isTiltingAtVertex` give wrong answers when a cycle lies upstream of i
*2026-11-14* · **`timeout 10m .venv/bin/python -W ignore workshop/rounds/127/toolsmith_cycgate.py` (modes seed, bag, glue, daudit; outputs `toolsmith_cycgate_*.out`)** · *workshop round 127, toolsmith, refereed by theorist (minor revision, answered)*

Scope: monomial parents, path-length weights, finite gl.dim; full enumeration n = 4, 5 (<= 5 arrows, no parallel arrows) plus an LNA-with-2-cycle glue family to nL <= 6 and a long-glue (length-4 relation) family; not Hom/End(T). Loop-at-i admission is vacuous (E-279, E-211: not new). New: (i) lemma (extends E-199): the D(i)-sourced letters of the mutated model form the mutation of the D(i) model (proof from Def. 3.2, credited to the referee); machine check on all 12 136 steps that (H1w), Theta' and leads on those letters equal the bare LNA's (E-326's (H3) extra X-letter test is vacuous for the recursive g). (ii) Library: the gate and `isTiltingAtVertex` err when a cycle lies upstream of i (counterexample b.a.g.x1: exact gate False, library gate True); in the long-glue family the library gate is wrong on 175 instances and J on 485, none admitted. Zero counts for relations of length <= 3 are forced by the cap. Power: planted dropped d-term caught (25 failures), planted relation caught by both gates, [AUDIT] control says NO. Code change: `isTiltingAtVertex` warns on cyclic quivers (`tests/test_cyclic_warning.py`, 13 passed); the gate itself is unchanged.

## E-330 — H-010 / T7: E-313's ValueError was a bug (`lnaMoves._copy` dropped `arrowRels`); with it fixed, no interior start-gap-2 pair lowers overlap in the 3 non-vacuous cells (margin 1, k <= 5, (8,l)(10,l') only); (8,3)(10,3) is vacuous at k = 4, 5, 6; no interior control, so the NO has no power
*2026-11-14* · **`timeout 10m .venv/bin/python -W ignore workshop/rounds/127/experimentalist_gap2fix.py ...` (and `experimentalist_nokey.py` for the k = 6 cell; outputs `experimentalist_gap2fix_*.txt`)** · *workshop round 127, experimentalist, refereed by skeptic (minor revision, answered)*

Scope: five shapes (8,3)(10,3) .. (8,5)(10,5), margin 1, no bystanders, k = 4, 5 (k = 6 for (8,3)(10,3) only), per-cell cap 280-585 s; four k = 5 cells and (8,5)(10,5) at k = 4 capped, undecided. The dedup key conflates parallel-arrow states; the k = 6 (8,3)(10,3) cell re-run with a faithful key (331 parallel states) still reaches no LNA. Amends E-313: the ValueError was the `_copy` bug, not a design limit. Same shapes at the left end lower in 4 of 5 at k = 4 and 5 (as F-022/H-011, E-288 predict); that is not an interior control, so the interior NO has **no power**. Code change: `_copy` carries `arrowRels` and `relCombinations`, with a regression test that fails on the old code.

## E-331 — H-032 / T10, n = 12 F-only key-guarded balls of depth 5 from one root per SNF class of the 10 split key groups (20 roots incl. duals; 58 214 nodes): 0 key-kept J != 0 steps in 129 813 gate-admitted steps
*2026-11-14* · **`timeout 10m .venv/bin/python -W ignore workshop/rounds/127/maverick_pureF.py fwd 12 5 <root>` (roots and counts in `maverick_pureF_out.txt`)** · *workshop round 127, maverick, refereed by skeptic (major revision; forward claim only promoted)*

Scope: n = 12, depth 5 forward only, library F-only walks, roots as listed. With E-317 this covers one root per SNF class of every split n = 12 group. Not claimed: any pure-F crossing at depth >= 6 (E-151/E-204 show pure-F walks reach key-kept J != 0 steps at n = 7 only at parent depth 7-8); anything backward. The backward claim (no LNA reaches the 13 crossing parents by pure-F walks) is **not promoted**: the referee found 3 of 397 J = 0 F edges in the F-only depth-3 ball of 003033030 (and its dual) with no J = 0 R inverse, so an R-only backward search can miss a pure-F route. Note for later backward searches: do not assume R inverts J = 0 F steps. Power: none for the forward NO beyond the depth stated.

## E-328 — H-027: every step of every shortest E-287/E-289 path B_n -> A_n (n = 5, 6, 7; 8, 11, 14 distinct steps) is an irreducible silting mutation by the any-slot certificate (Aihara-Iyama Prop 2.36 + Thm 2.35), so by Thm 2.31 each T_i is silting and the paths are chains of tilting mutations; the one secondary-source input is D^b(B_n) ~ D^b(kD_n) (Happel-Seidel note, UNVERIFIED)
*2026-11-13* · **`.venv/bin/python workshop/rounds/126/scholar_irred.py 5` (and 6, 7; outputs `scholar_irred_{5,6,7}.out`)** · *workshop round 126, scholar, refereed by theorist (minor revision, answered)*

Scope: the E-287/E-289 shortest paths at n = 5, 6, 7 only; object lists rest on the exceptional-object count of D^b(B_n) = n(n-1) up to shift, which comes from B_n ~ A_n (Fosse Cor 4.6, E-280/E-285) and A_n = Lambda(n, n-1) of type D_n (secondary source). Power: the certificate says NO on 2 two-step exchanges per n and on 6 of 6 planted composites; the controls cannot detect a missing object. The E-289 left/right swap is unexplained. This supports closing the generation question at these n; it does not give generation for general n.

## E-327 — H-030 / T11: of the 8 minimal length-3 over-admissions of E-312, 5 have exactly E-080's shape (514, 1629, 1944, 2257, 2794; three on the R side), 2 are E-080 plus one extra surviving path (871, 1806), 1 is E-112's two-arrow circuit (3277); the Ladkani 2.3(c) injectivity test (= `tiltingPlus` = `mutation.isTiltingAtVertex`) refuses all 8 and agrees with Hom-verified tilting on 298 337 of 298 337 random acyclic (vertex, side) cases at n = 5-8
*2026-11-13* · **`timeout 10m .venv/bin/python -W ignore workshop/rounds/126/skeptic_inj.py seeds` (and `planted`, `sweep ...`; `skeptic_inj2.py` for n = 8, non-unit coefficients, three-term relations)** · *workshop round 126, skeptic, refereed by experimentalist (minor revision, answered)*

Scope: random acyclic binomial parents (p - q, coefficient -1; p + c q for c in +-{2..9}; a thin one-3-term-relation sample) at n = 5-8; the shape split of the 8 is by hand reading of the printed lines, not by script. Power: the E-080 algebra is the NO control (refused by injectivity and by Hom), the abd = acd square the YES control. Not new as a mechanism (E-059, E-151, E-318, library docstring; E-112 hand-built nn); new is the classification and the agreement count. Consequence: the gate over-admission of H-030 is closed by a test already in the library but off by default in guarded walks.

## E-326 — H-023 / T5: on all 34 monomial cyclic Nakayama parents of finite gl.dim (n = 2-5, relation length <= 4 or 3; 149 vertex instances, 20 with a loop letter at i), (LF), (H1w), (H3) and H(I) = 0 hold; g is not letter-additive affine in (weight, degree, 1) (proof); (C)/(LF) depend on the presentation: a 5-vertex acyclic parent fails both for every grading and meets (C) after a change of arrows
*2026-11-13* · **`.venv/bin/python -W ignore workshop/rounds/126/theorist_cycparent.py 14` and `--sweep 2:4, 3:4, 4:4, 5:3`; `theorist_tally.py`; `theorist_creach.py`** · *workshop round 126, theorist, refereed by skeptic (minor revision, answered; skip criterion corrected from a size cap to the Kupisch gl.dim test, counts 33 -> 34 parents, 144 -> 149 instances)*

Scope: formal cancellation only; the steps are not gate-admitted (i lies on a cycle, E-279), so Hom/End(T) and H-023's gate statement are untouched; A side only (A^op not run). (H3)(ii) rests on two Anick facts marked weakest; the H = A check on parent P compares dimensions only. Power: [KUPISCH] control lists finite-gl.dim classes independently and finds none missing; the referee's re-run caught the one skipped parent. Not proved: the unique-top claim and strict lowering of d_H.

## E-325 — S-1 / H-026: at n = 13 h = 2, 3 and n = 15 h = 3 (lone-3 key classes, head end, whole class, families rules / mut / der) one mutation orbit and one derived-move orbit carry both image keys at K = K0; the image key is constant on every K >= 1 restricted component by construction (moves between K >= 1 rows induce moves of the image) and changes only through a few K = 0 "bridge" components; `rules` orbits are almost always one-key because only 1 / 1759, 2 / 1814, 4 / 5323 `rules` K = 0 components are bridges; E-307 (3) is automatic
*2026-11-12* · **`timeout 10m .venv/bin/python workshop/rounds/125/experimentalist_transit.py 13 3` (21 s); `... 13 2` (31 s); `... 15 3` (3 min 18 s)** · *workshop round 125, experimentalist (revision of round 123), refereed by maverick (minor revision, answered)*

Scope: the three classes above only; head end; moves are the library families, assumed to be derived equivalences (not re-checked with the mutation engine); orbits are lower bounds for derived classes; the K >= 1 restriction property is a code check of the rewrite tables. Power: the induced-move test says NO on all 8 / 16 / 32 key-changing edges (a library move cannot change the key) and never on K >= 1 edges; the `rules` shuffle control fires (data 0 mixed components against hundreds shuffled).

Result: the mixed orbit holds image keys 0 / 1 in proportions 102 / 65 (n = 13 h = 3), 608 / 128 (13 h = 2), 508 / 257 (15 h = 3) of its K0 rows; this extends E-141 and E-146 (central classes) to off-centre classes and is not a new negative. Every move between two K >= 1 rows is a `stripLengthTwo` self-loop or a library move of the image at n - 1 (63 769 / 63 769 `mut` edges at n = 15), so constancy of the image key on K >= 1 orbits is empty and E-307 (3) is automatic. The class-level form of H-026 is therefore a statement about the K = 0 bridges (which rows connect components of different image keys, and the largest K reached on each side). No law in n or h for bridge depth is claimed.

Consequences: H-026 stays SUPPORTED at key level, odd n; its class-level form is reduced to the bridge question (S-1 thread). F-blockers unchanged.

---

## E-324 — T10 / H-015, H-024: at n = 11, SNF(3C + C^T) = coker(Phi - 3) separates the E-318 pair; on the 72-group, on 92 key-kept unimodular plants and on every LNA key group n = 8..12 the invariants X_{+-2, +-3} induce no finer partition than SNF(S) except X_2 at 5 groups (n = 10, 12); a single pair has no logically independent Cartan-level second witness; X_3 is not a function of (key, SNF(S), SNF(SK)) on unimodular forms
*2026-11-12* · **`timeout 10m .venv/bin/python -W ignore workshop/rounds/125/maverick_skew.py`; `maverick_skewscan.py plant 3000 | keyplant | scan 8..12`; `maverick_formctl.py`** · *workshop round 125, maverick, refereed by theorist (minor revision, answered)*

Scope: n = 11 key group of 72 and the 6 nodes of E-318's walk; plants are unimodular forms (not LNAs); LNA scan of every key group n = 8..12 with SNF(S), SNF(SK), X_{+-2}, X_{+-3}; form-level control on random lower unitriangular C, n = 4..6. Power: the E-318 pair gets NO from X_{+-3} (truth NO); the form-level control fires (X_3 splits 1 / 22 / 234 (key, SNF(S), SNF(SK)) classes at n = 4 / 5 / 6, referee found 1 / 23 / 236); the planted P^T C Q error (100 / 100 caught) is a code check only.

Result: X_a := SNF(aC + C^T) = coker(Phi - a) is a Z-congruence invariant, hence derived for finite global dimension by the same necessity step as H-024. X_3, X_-3 separate 003033030 from 030330030, but they separate exactly where SNF(S) does: 0 exceptions in 92 key-kept plants (and in the 82 S-fixed plants that keep the key), and on LNAs n = 8..12 X_{+-3} never splits a (key, SNF(S)) class; X_2 splits 5 groups (n = 10: 2, n = 12: 3), each also separated by the F-047 profile. For a single pair every Cartan-level witness certifies non-congruence of C, so a second Cartan invariant is a second computation, not a second argument. The Hochschild cohomology of an LNA is trivial and gives nothing. The referee's counterexample shows X_3 differs on unimodular forms with equal key, SNF(S), SNF(SK) (n = 4, prime 5; n = 5, 2-adic); on LNAs it is only observed, no lemma.

Consequences: E-318's crossing cannot be given an invariant independent of the H-024 necessity step at this scope; its independence has to come from a second crossing (E-323). No status change.

---

## E-323 — T10 / H-015, H-032: second crossings of a derived class by key-guarded F/R walks: n = 12, key group of 47, the key-kept J != 0 step F3 at 0040033030·F3 R9 F3 (non-tilting) changes SNF(S) tail (1,1,20) -> (1,1,12) and a 5-step walk joins the inequivalent LNAs 0040033030 and 0400330030; at n = 11 (group of 72) 4 of the 7 duality orbits of the 13-class cross at depth 4; all 50 key-kept J != 0 steps found in 93 balls are non-tilting, change SNF(S), have an R move, and have no gate-admitted way back
*2026-11-12* · **`ROOTS=... DEPTH=4 timeout 10m .venv/bin/python -W ignore workshop/rounds/125/toolsmith_jxclass.py 11 | 12`; `toolsmith_jxhit12.py`; `toolsmith_jxhit2.py`; `toolsmith_refuse.py`; `toolsmith_refuse19.py` (full list in the submission)** · *workshop round 125, toolsmith, refereed by skeptic (minor revision, answered)*

Scope: n = 11 group 5 (72 LNAs; all roots at depth 3, the 13 roots of the 13-class and 4 of the 59-class at depth 4); n = 12 three roots at depth 4 (0040033030, 0003033030, 0030334400); guarded F/R BFS with the round-122 semantics, 93 balls (labelled counts, ISO = 0). Not covered: other n = 12 roots, depth >= 5, multi-vertex moves, the 59-class side beyond four roots. Power: rediscovers E-318's hit (4 steps, same paths); the library J test agrees with perI on 9 010 / 9 010 admitted steps; the planted edges check the classifier only. The skeptic re-ran the n = 12 crossing (479 s) and joined the pair with its own flint SNF on brute-force Cartan matrices, and replayed all 50 steps.

Result: (1) n = 12 group of 47: the E-317 depth-4 F-only ball of this root was "all J = 0" because the library walk is F-only; the crossing path uses an R move. This is the first walk-level failure of H-032 inside its own first case. (2) n = 11: none of the 72 roots crosses at depth 3; at depth 4 8 of 13 roots in the 13-class cross (48 steps, 7 parents); E-318's "one hit in 20 roots" sampled one 13-class root. The 203033030 site is a second LNA-to-LNA join (one J = 0 step to the 59-class LNA 230330030). (3) All 50 key-kept J != 0 steps are crossings (E-316's 19 n = 9 steps were all harmless, so this is no law). (4) Every crossing path contains an R move; E-317's F-only depth-5 balls at n = 12 hold no node of SNF tail 12. (5) From none of the 50 children does a gate-admitted step lead back to its parent, so a walk from the larger SNF side cannot use these edges. (6) New opt-in `refuseNonTilting` in `mutationSearchDepthFirst` / `linesReachedFrom` (default off, 2 tests in `tests/test_search_soundness.py`): it refuses every one of the 19 audited F-010 J != 0 steps of E-316 (each of those joins starts and ends at the same root, so no LNA-to-LNA merge is lost), refuses all 50 crossings, and prunes none of the recorded F-041 merges at n = 8, 9.

Consequences: T10 answered YES at two key groups and 2 values of n; "a key group is one derived class" (R-017) now fails by a second, independent walk crossing; H-032's walk side fails at its first case; the `refuseNonTilting` option is a candidate default for guarded F/R walks (not made the default). F-candidate: the crossing at scope (E-318 + E-323), to be written at the conference of round 128.

---

## E-322 — T5 / H-031, H-023: (LF) is proved for every Construction-2.2 parent with a positive homogeneous weight satisfying (C) (vertex shift at i); on 10 small LNAs (n = 4-6, 82 vertex instances, both sides) (H1w), (H3) and H(I) = 0 are machine-checked on real parents; round 122's (H1) clause 1 is NOT implied and is never used (replace by (H1w)); finite-dimensional loop parents, Hom/End(T) untouched
*2026-11-10* · **`.venv/bin/python -W ignore workshop/rounds/123/theorist_lnaparent.py` (1 s); `.venv/bin/python -W ignore workshop/rounds/123/theorist_shift.py` (< 1 s)** · *workshop round 123, theorist, refereed by scholar (minor revision, answered)*

Scope: (LF) is a proof, given (C) (w(p) > w(b) for every non-A letter p from i and every degree-0 arrow b from i; implied by equal A-arrow weights or |A| = 1); (C) is sufficient, not necessary (referee's toy kQ/(a1 c d - a2 d, a1 e) has (LF) with w(e) = 1 and (C) fails; whether every parent can be reweighted to meet (C) is open). The machine checks cover A4 20, 30; A5 220, 230, 320, 020, 202; A6 2220, 3300, 2400, every vertex with an out-arrow, on A and A^op, plus one hand-built non-LNA tree (whose H = A is not machine-checked; Anick resolution). The 82-instance (LF) check is vacuous (letter quivers on a line are acyclic): the Proposition rests on the proof. Controls: c = max w(A) outside the shift interval gives a weight-0 letter on 82 of 82 (NO); a dropped d-term fails H = A; unequal weights w(a2) = 5 give (LF) NO; planted g and the closed ideal (a*) are caught. (H3) is found per instance (10 instances with remaining Theta letters, 8 gate-admitted), not proved for LNAs in general.

Result: (H1w) (every Theta letter with a linear term has a pivot not in Theta, in no other letter's linear part, pivots distinct) is what Lemmas 1-2 of E-319 use; E-319's clause "only Theta letters have a linear term" fails on 26 gate-closed LNA instances and on one gate-admitted J = 0 tree step and is never used. Prior record: cancellation for no-loop parents is E-235 (via omega-reduction), E-256, E-279; new here is reaching real parents without the omega-reduction (per instance) and the proof of (LF).

Consequences: H-031's hypothesis (H1) reads (H1w); H-023's loop joint then rests on (H3) for real parents and Hom/End(T) only. No F/R change.

---

## E-321 — T10 / H-015, H-032: replay of recorded merges at n = 8-10: the 19 n = 9 F-010 joins each contain exactly one J != 0 step (the audited one, by construction) with q_S, SNF(S), signature constant at every node (258 steps, 239 J = 0); the library's LNA-to-LNA merges (F-037 5 printed paths, F-054, C(2,4,5), F-041 at n = 8, 9, 10) contain no J != 0 step, and that zero is forced: the depth-3 key-guarded balls of all F-041 pairs (2 396, 18 518, 117 642 distinct edges) hold no key-kept J != 0 edge; E-318's walk is flagged
*2026-11-10* · **`timeout 10m .venv/bin/python -W ignore workshop/rounds/123/skeptic_mergereplay.py records|extra|f037|control`; `skeptic_f041.py N [LO HI]`; `skeptic_ballJ.py N [LO HI]`; classifier `skeptic_jtilt.py` (copy of E-317's)** · *workshop round 123, skeptic, refereed by toolsmith (minor revision, answered)*

Scope: recorded merges with a printed or regenerable path only; n = 7 "25 of 25" paths, E-032's n = 10/11 merges (no paths stored), n = 11, 12 not covered; F-037 is 5 printed paths of 19 hits. Power: E-318's 5-step walk is flagged (step 4 J != 0, `tiltingPlus` false, SNF tail (1,2,4) -> (1,2,2)); the two planted cross merges fail at the meet isomorphism, not at a step (one INV comparison, not independent). At n = 9 only q_S can say NO (SNF(S) and signature are equal for the F-010 halves). Every pair that meets has exactly one meeting key (n = 8: 10 of 10, n = 9: 52 of 52, n = 10: 206 of 206).

Result: the answer to "do the recorded merges use a J != 0 step?" is: the 19 audited joins do, all inside one q_S class; no recorded LNA-to-LNA merge does, and none could, since the balls they are drawn from have no such edge. So E-318's crossing is not contradicted by, and not reachable from, any recorded merge; this is not evidence that the library walk cannot cross from other starts (E-318 is one). Prior record: E-316 (q_S at the 19 steps), E-169 (C(2,4,5) replay, J = 0), E-156 (F-041 n = 8), E-164 (F-037 edges). INV constancy along J = 0 steps is a weak necessary-condition test of H-023; none failed.

Consequences: the recorded F-only merges stand (answers E-318's open point at n <= 10); the `mutationSearchDepthFirst` docstring claim (a guarded walk stays in one derived class) stays false for R / J != 0 walks. A default J != 0 refusal in the library would prune 0 edges in these balls and refuse E-318's walk (toolsmith; regression: F-041 counts unchanged, E-318 walk refused).

---


## E-315 — T5 / H-031, H-023: no published splitting lemma covers H-031 (Keller-Yang 0906.0761v3 Lemma 2.10, DWZ 0704.0649v4 Thm 4.6, Oppermann 1504.02617v1 read in LaTeX); on the formal models M1, M2, M4, M5, M6 only, the raw kM fails KY's direct-sum hypothesis (4, 12, 10 mixing terms in M1, M4, M5) and the dg-ideal condition of its proof (2, 6, 3); literature
*2026-11-08* · **`.venv/bin/python -W ignore workshop/rounds/121/scholar_splithyp.py`; `.venv/bin/python -I workshop/rounds/121/scholar_kynumbers.py <KellerYangDerEqQuivMut.tex> T:DWZreduction 2.9 L:reduction lemma:Mittag-Leffler 9.9`** · *workshop round 121, scholar, refereed by theorist (minor revision, answered)*

Scope: three sources read in LaTeX (fetched under the STEERING arXiv permission, not committed); hypotheses tested mechanically on the round-106 models M1, M2, M4, M5 and the no-loop control M6, not on any Construction-2.2 parent; journal versions unseen. Result: DWZ Thm 4.6 is for loop-free QPs in the complete path algebra (degree 0); KY Lemma 2.10 is for complete Ginzburg algebras of a *direct sum* with a trivial QP; kM always has the degree-1 loop f at i and is not completed. Controls: the E-309-substituted M5 generators pass both tests (0, 0); planted mixing terms are caught. The mechanism is matched, not the statement: DWZ Lemma 4.7 (unitriangular substitution; the limit of Lemma 4.8 needs completion) ~ H-031's substitution step; KY Lemma 2.10's word-length proof ~ the Kunneth step of E-290/E-309; M5's three Theta letters in the reduced part still need Lemma A (E-240). Theorem numbers are those of the LaTeX (KY counter shares subsections; the round-110 counter script misnumbers KY). Consequence: the loop joint of H-023 does not close by citation; H-031 stays the workshop's own lemma, still moot for library steps (E-279). Open: whether KY's word-length argument works without completion (E-284 weights are negative on star letters). Summaries: `research/literature/0906.0761-keller-yang-derived-equivalences-qp.md`, `0704.0649-dwz-quivers-with-potentials.md`.

---

## E-316 — T10 / H-015: at n = 9 (F-010 key group) all 19 recorded key-kept perI J != 0 steps (E-233, E-234, E-239, E-244, E-254) keep q_S and every child was already in its parent's J = 0 component, so q_S could say NO only if H-023 failed; E-306's three balls hold 2 of them (rediscovery); the depth-6 ball is not a T10 test
*2026-11-08* · **`timeout 10m .venv/bin/python -W ignore workshop/rounds/121/skeptic_jcount.py replay`; `... ball 3060000 4`; `... ball 3304000 5`; `... ball 2400230 3`** · *workshop round 121, skeptic, refereed by experimentalist (minor revision, answered)*

Scope: n = 9, F-010 group, one-vertex perI J != 0 candidates only; balls 3060000 depth 4, 3304000 depth 5, 2400230 depth 3, plus 17 further steps replayed from their recorded paths. Counts: 99 / 423 / 0 perI candidates, 1 / 1 / 0 key-kept (E-306's 2, confirmed); q_S equal on 19 of 19 (the 19th, E-254, added after pre-registration). Power: none on the real steps; the planted cross comparison is E-306's half-separation bit repeated, not 19 controls. 17 of 19 steps repeat the path's last move, 2 do not occur in the path, so no common shape is claimed. Consequence: the depth-6 ball should not be proposed as a T10 test (it is not overnight-sized either: E-244 scanned it in commands <= 10 min); the NO-capable route needs a step outside the parent's J = 0 component (multi-vertex steps the perI flag misses) or a second instrument (E-317).

---

## E-320 — T5 / H-031, T3/T8 / H-024: Etnyre-Ng-Sabloff math/0101145v3 (proofs of Cor. 3.11 and Thm. 3.10, Move III, Sec. 6.3) give a non-completed pair-cancellation lemma for semifree dg path algebras under triangularity (T) + a pair condition (P); on the formal models M1-M6 (raw kM, not Construction-2.2 parents) it reproduces E-290's remainder and E-309's letter counts only; Bastian-Holm-Ladkani 0906.3422v4 Prop. 2.1 is a second source for H-024's congruence step
*2026-11-09* · **`.venv/bin/python -W ignore workshop/rounds/122/scholar_ens.py`; `.venv/bin/python -W ignore workshop/rounds/122/scholar_hsign.py`** · *workshop round 122, scholar, refereed by theorist (minor revision, answered)*

Scope: sources read in LaTeX: ENS math/0101145v3 (Sec. 3.3, 6.3), Kalck-Yang 1803.08192v1, Van den Bergh 1008.0599v3 App. A, BHL 0906.3422v4 Sec. 2.1 and 1012.4661v2 Sec. 1-2; Chekanov not read (PostScript). The lemma is extracted from ENS's two proofs, not stated there (Cor. 3.11 as stated is homology invariance). ENS work over Z[t,t^-1] with one vertex; the transfer to k^n is argued (commutativity is never used; the referee checked it), only the sign of the homotopy H is machine-checked (ENS's convention needs (-1)^{|prefix|+1}, the repo's engine (-1)^{|suffix|+1}; the wrong pairing fails on 400-518 of 780 words). Remainders agree with E-309 by letter counts only (8, 9 letters; 3, 3 Theta letters), no letter bijection or dg isomorphism. "Only step left is Lemma A" is limited to M1, M2, M4, M5; for M3, M3b the Lemma-A shape of the remainder is open. Correction to round-121 `scholar.md` item 3 (not to E-315's text): M4, like M5, keeps 3 Theta letters in the reduced part. H-024: the Phi clause and BHL Prop. 2.2 need C invertible over Q; BHL's F_3 asymmetry (1012.4661 Ex. 2.31, C C^{-T}) and the repo's q_S of C + C^T (E-265, E-292) are different local obstructions to Z-congruence; Nikulin 1.13.3 stays UNVERIFIED. Power: predicate power only (planted cycle and planted pair refused; plants are not dg algebras); stabilisation S(M1) control cancels and returns M1's remainder.

Consequences: H-031's missing ingredient has a published non-completed source for substitution and trivial-part removal (E-319 proves them independently); H-023 untouched.

---

## E-319 — T5 / H-031: on 13 formal dg loop models only, with a positive-cycle condition (LF) the substitution and trivial-part steps are proved without completion, direct-sum splitting or product pivot, and Lemma A then applies to the ten E-284 models plus M4', M5', M9; Construction-2.2 parents and Hom/End(T) not touched
*2026-11-09* · **`.venv/bin/python -W ignore workshop/rounds/122/theorist_h031.py` (`--engine 12` adds the E-284 engine to weight 12)** · *workshop round 122, theorist, refereed by experimentalist (minor revision, answered)*

Scope: 13 formal models: E-284's M1-M5, M3b, M7, M7b, M8A, M8B plus M4', M5' (spectators), M9 (d f = ab + mec, c != b); Def. 3.2 signs as E-202. Lemma 1 (substitution, proved elementary under (LF) plus (H1)), Lemma 2 (trivial-part removal, proved by filtering on E-letter number), Lemma 3 (Lemma A on the remainder, proved given E-240 and Bergman's diamond lemma, cited from memory with no theorem number matched) under shape hypothesis (H3) (a weight g with a single leading word x_theta y_theta per remaining Theta, disjoint x's and y's, bijection with composable pairs). (LF) checked per model, not proved for Construction-2.2 parents (T5 open); the g-search is a box search; M4 and M7b fail (H1) and cancel only after a parent automorphism (checked as dg isomorphisms). M5 passes directly: E-309's product-pivot is the image of a -> a + me. M9 lies outside E-309's recipe; whether another triangular substitution brings it to H-031's stated shape is not decided. The lower-order terms need not lie in the Theta ideal (round-118 proof assumed they did). Referee: seven further variants of M5, M7, M9 (weights, coefficient 2, extra terms) all have a g and H(I) = 0 to weight 12; three non-acyclic near-misses give NO (engine bad cells 2, 12, 7 at W = 9). Power: weight-0 cycle, planted sign, dropped term, planted g (10 of 10) and four near-miss ideals all say NO; the planted-g control tests the lowering clause only; (H1) NO on M4/M7b is a limit, not power.

Consequences: H-031's stated hypothesis (pivot-reducible loop, triangular substitution) is not the one the proof uses; H-031 amended to (LF)+(H1)+(H3) on formal models. M3, M3b, M7, M7b, M8A, M8B, M9 cancel by proof (previously E-284 engine evidence only).

---

## E-318 — T10 / H-015: at n = 11, in the key group of 72 LNAs (13 + 59 by SNF(C + C^T)), the gate-admitted key-kept J != 0 right mutation F3 at P = 003033030·F3 R8 F3 changes SNF(S) tail from (2,4) to (2,2) (det C = 1, acyclic both), so it is not a derived equivalence, and a 5-step key-guarded F/R walk joins the inequivalent LNAs 003033030 and 030330030; H-015 refuted in its step reading; 20 roots searched at n = 9..11 (depth 4-5), one hit
*2026-11-09* · **`timeout 10m .venv/bin/python -W ignore workshop/rounds/122/toolsmith_jxhit.py`; `toolsmith_jxsearch.py` (search table), `toolsmith_jxlib.py`, `toolsmith_jxgroups.json`** · *workshop round 122, toolsmith, refereed by skeptic (accept)*

Scope: n = 9 (F-010 group, 2 roots, depth 5), n = 10 (3 groups, 6 roots, depth 4), n = 11 (6 groups, 12 roots, depth 4); guarded BFS with F and R single-vertex mutations, about 304 000 gate-admitted steps, 108 500 nodes. Not covered: n = 12, other roots per class, multi-vertex moves, depth >= 5 at n = 10, 11. One hit (and its mirror), at one group, from one root. The library's own F-only walk (`linesReachedFrom`) does NOT reach the hit from 003033030 at depth <= 6, so recorded merges stand until replayed for J != 0 steps. Necessity step: derived equivalence of finite-global-dimension algebras gives Z-congruent Euler forms, hence equal SNF(S). Referee's independent check: Cartan matrices of P and X rebuilt by own rational linear algebra from the library-built algebras (all relation coefficients +1, so no R-016/E-312 artefact); SNF tails confirmed by counting solutions of Sx = 0 mod 4 and mod 8 (P: 32, 64; X: 16, 32); the two LNAs are separated by hand-built Cartan matrices without any walk. Other 19 roots: no key-kept J != 0 step with a child outside the parent's component (n = 9: the 2 known steps join, E-316). Power: planted crossing edges admitted by the guard and said NO by the step test (n = 9 and n = 11), planted in-component edges YES (2 of 2). Reruns: hit search 333 s (claimed 200), planted control 28 s (claimed 9).

Consequences: H-015 REFUTED in the step reading (a key-kept admissible step need not be a derived equivalence); the guard is not sufficient for derived equivalence. Answers T10's question YES at n = 11. R-candidate "a key group is one derived class" now broken at two groups (47-group E-314, this 72-group). `search.mutationSearchDepthFirst` docstring and any claim that a guarded walk stays in one derived class are false for walks that use R moves and J != 0 steps; whether any recorded F-only merge uses such a step is untested.

---

## E-317 — T10 / H-032: the n = 12 key group of 47 falls into 9 census orbits (6 in the SNF-14 class, 3 in the SNF-33 class), none mixed; guarded balls to depth 5 (one side depth 6) contain only J = 0 tilting steps (7300 classified), so they cannot cross the SNF split by theorem and give T10 no walk-level test
*2026-11-08* · **`.venv/bin/python -W ignore workshop/rounds/121/maverick_census47.py` (CHECK=1 for the whole-length census); `ROOT=3040500030 DEPTH=5 .venv/bin/python -W ignore workshop/rounds/121/maverick_ball47.py`; `.venv/bin/python -W ignore workshop/rounds/121/maverick_jtilt.py 3040500030 5`** · *workshop round 121, maverick, refereed by skeptic (minor revision, answered)*

Scope: n = 12, the one group of 47 (key (1,1,-2,-4,-2,3,6,3,-2,-4,-2,1,1)); census orbits sizes 4,4,2,2,1,1 (14-class) and 13,13,7 (33-class), 136 in-group edges, 0 across the split; step classification (referee's `jtilt`, copied) on three balls (4155 + 1550 + 1595 steps), all J = 0, key-kept, tilting; guard-off ball = guard-on ball. A mixed orbit could only have been a census bug (census moves are derived equivalences), so the result is the partition: under known moves each SNF class is not one orbit (lower bound for H-032; deeper walks may join them). Constant SNF along the balls is a code check, not H-015 evidence. Power: detector flags 33 of 33 planted nodes, 0 of 14; walk-level none. Open: a ball from this group with a J != 0 or non-tilting step (depth >= 6 per side, over the cap); whether deeper walks join the orbits within a class.

---

## E-314 — T3/T8 / T6, backlog items 16, 19: E-269's Z-congruence search says NO on 21 q_S-separated planted pairs at ONE n = 11 group (lam 1.458, |det S| = 8) and YES on 292 of 292 same-q_S controls; the singular n = 12 group of 47 splits by SNF(S) into 14 + 33 LNAs (not one derived class); planted power at the other low-lam groups and at n = 12 is not shown
*2026-11-06* · **`NN=11 timeout 10m .venv/bin/python -W ignore workshop/rounds/119/maverick_plant3.py 3 3 40000 6 SEED` (SEED 1..9), `maverick_qsgroups.py 300`, `maverick_sing.py 3 40,100,250 8`, `maverick_sing_cross.py 4 100`** · *workshop round 119, maverick, refereed by scholar (minor revision, answered)*

Scope: planted pairs are non-LNA Cartan matrices (3-4 entries changed) with the same Phi charpoly, det C = 1 and det S as lnaCartan(2,2,2,2,3,0,0,0,0) but a different q_S (Nikulin 1.9.4): 21 pairs (20 distinct), 9 seeds, slack 0.5 and 20, all NO; 292 of 292 in-domain same-q_S perturbations YES. The slack-0.5 NO is nearly trivial (one lattice vector); slack 20 (224-248 vectors) carries the power claim. For |det S| in {3, 4, 5, 6, 11} (n = 9..12 groups sampled) every in-domain perturbation keeps q_S, so no planted pair exists and power at those groups, and for every n = 12 group, is NOT shown. Singular search (rank 14/26 commutant lattice, ||P||^2 <= 100, no proven bound): YES with explicit P on same-class pairs; the group of 47 has SNF(S) = (0, 1^10, 20) on 14 members and (0, 1^10, 12) on 33 (SNF recomputed independently by the referee with sympy), and SNF(S) is a Z-congruence invariant, so by the Ladkani chain (E-308) the two classes are not derived equivalent; the lattice search found no P on 4 of 4 cross pairs (corroboration only). The group of 20 is homogeneous (its lam 1.0001 is noise: no Salem factor).

Consequences: answers E-291's "no power at lam < 1.5" at one group only (still no power at n = 12). E-291's sentence "SNF(S) agrees within each group" holds for the four nonsingular n = 12 groups only; E-291 did not test singular groups (no conflict with E-197 / E-209). Item 19: H-017 amended (H-017b text in `workshop/rounds/119/maverick.md`, last section; test is an overnight proposal, not run, with the planted-defect minimum-detectable-effect delta* fixed first).

---

---

## E-313 — T7 / H-010, backlog item 10: no start-gap-2 pair (margin 1, no bystanders) lowers overlap in three non-vacuous cells (k = 4: two, k = 5: one); k = 5, 6 otherwise capped at 170 s or an engine ValueError; no control exists (no power); item converted
*2026-11-06* · **`for k in 4 5 6; do timeout 10m .venv/bin/python workshop/rounds/119/experimentalist_gap2.py $k 1 170 "8,4:10,4;8,5:10,5;8,3:10,3;8,4:10,3;8,5:10,4"; done`, `experimentalist_trace.py`** · *workshop round 119, experimentalist, refereed by theorist (minor revision, answered)*
*Amended round 127 (E-330): the engine ValueError was the `lnaMoves._copy` bug, fixed; it was not a design limit.*

Scope: pairs (8,l)(10,l') only, margin 1, via E-288's `localMutationSequences`. Cells that reached an LNA: (8,4)(10,3) at k = 4 (6 LNAs, min 2) and at k = 5 (11 LNAs, min 2, 223 s uncapped), (8,5)(10,4) at k = 4 (4 LNAs, min 3); none lowered. (8,4)(10,4) and (8,3)(10,3) at k = 4 reached no LNA (vacuous: no power even for "stays at base"). (8,3)(10,3) at k = 5, 6 raises ValueError in `arrowPaths.lift` (the engine cannot read a stored vertex-sequence relation across parallel arrows; documented design). Not decided: k = 6 for any cell. The referee notes E-288 already records this null on three-relation chains and declined the same overnight proposal; the pairs are new patterns but add no new verdict. Overnight proposal not approved (see proceedings). Preferred retirement route: a theorist argument whether H-010's end-only reasoning excludes lowering for gap-2 starts.

---

---

## E-312 — T11 / H-030, backlog item 15: the round-118 "redundant length-3 relation" failures (E-310) came from the harness passing the coefficient -1 as the residue 32002 into the repo's rational arithmetic; with -1 passed as -1 the repo agrees with Hom-verified tilting on seed 1614 (8 of 8 cases) and failures on the E-310 sample fall from 71 to 8 (the E-080 over-admission on minimal presentations); coefficients +-1, n <= 6, N sample
*2026-11-06* · **`.venv/bin/python -W ignore workshop/rounds/119/toolsmith_fix1614.py` (seed 1614, 2 s), `... toolsmith_fix1614.py N 5 0 6000`, `... N 6 0 4000`, `toolsmith_minimal8.py`, `.venv/bin/python -m pytest -q tests/test_redundant_presentation.py -m "not slow"` (5 passed)** · *workshop round 119, toolsmith, refereed by skeptic (minor revision, answered)*

Scope: coefficients +-1 only; n = 5 (N5 seeds 0-5999, 319 parents) and n = 6 (N6 seeds 0-3999, 617 parents); not n >= 7, not other coefficients, not the cyclic/parallel samples (0 failures anyway). Over the rationals `x + 32002 y` and `y + 32002 x` (a length-2 relation and its length-3 consequence with different scalings) are independent and force x = y = 0, so the repo was handed a different algebra, and `isInIdeal` was right about it. The failing step is not in `isMutable`, `mutateAtVertex` or `reduce`; the repo already treats a redundant relation correctly (`isInIdeal` is by ideal; `reduce` calls `_minimalGenerators`). Failing vertex/side cases: 71 with the old encoding, 8 with -1 (seeds 871, 514, 1629, 1806, 1944, 2257, 2794, 3277), all computed minimal by ideal membership (`toolsmith_minimal8.py`; control: seed 1614 flags its redundant relation); these are E-080-type gate over-admissions. The "71" is not comparable with E-310's 74 anomaly lines in 9 of 206 parents (different sample and unit). Refuse-or-minimalise: neither is needed (retired); the hazard is the caller's arithmetic: a residue mod p is a different algebra. A one-sentence docstring note in `isMutable`/`mutateAtVertex` was proposed, not made. Code: new `tests/test_redundant_presentation.py` only.

---

---

## E-309 — H-023 / H-015, backlog items 9, 13: the formal dg loop models M4 and M5 cancel (kM -> N a quasi-isomorphism) for all weights; E-305's open points closed: the 2 NO children are not trees (cycle rank 3; no refused child at n = 7 class 1 is a tree), HH^2 = 1 for the ab = 0 square by Bardzell's resolution, corruption counts 69/30/13 and 78 (not 84)
*2026-11-05* · **`.venv/bin/python workshop/rounds/118/theorist_m45_struct.py`, `theorist_m45.py`, `theorist_letters.py`, `theorist_bardzell.py`, `theorist_nochildren.py` (each under 10 min; the n = 7 walk rebuilt with `workshop/rounds/069/skeptic_c1_13.py 1 540 23000`, about 17 min in two segments)** · *workshop round 118, theorist, refereed by experimentalist (minor revision, answered)*

Scope: FORMAL DG MODELS ONLY (M4: two arrows i -> j, d f = (a1 - a2) b; M5: loop f, arrows a, m, e, d f = ab + meb; printed differentials of Oppermann Def. 3.2 with sign `last = -1`, E-202). Proof by a triangular change of generators (M5 also a product-pivot step) to the shape of Lemma A (E-240, any base k^n) plus a g-filtration; machine checks: generator bijection and word counts by length <= 5 (M4 52 190 = 52 190, M5 10 571 = 10 571), E and B d-closed, explicit inverse substitution. NOT covered: Hom/End(T) for M4/M5 (infinite-dimensional as bound-quiver algebras), so H-023 itself stays OPEN; other loop shapes; the existence of the product-pivot substitution for every model of the form (proposed as H-031); journal signs. Item 13: n = 7 class 1 walk, 75 J != 0 steps (13 kept-with-D=0 chains, 56 refused): refused children have undirected cycle rank 1 / 2 / 3 = 36 / 18 / 2, none a tree; the two NO children (steps 57, 61, HH^1 = 1) are the rank-3 rows; this says where the refusals lie, not that the NO answers are right. HH^2 = 1 for the ab = 0 square: Bardzell's minimal resolution (independent of E-305's bar complex), four known values reproduced and NO between [1,1,1] and [1,1,0]. Corruptions: 69 planted, HH differs in 30, Cartan equal to the child in 13 of those; E-300's "84" counted the 6 true chain moves, correct figure 78 (E-306), "34 of 84, 50 left" reads "34 of 78, 44 left". The author rebuilt the walk (not independent); referee re-ran all scripts and re-expanded M4's substitution by hand. M3/M3b (two loops) not done.

---

## E-310 — T4 / T10, backlog items 13-15: at widths 5-6, lengths <= 8 the H-020 class-B first-step (arrows, relations) delta is a per-rule value that transfers across lengths (82 of 82), no formula found; gate = tilting and the F/R side convention hold for parallel-arrow and cyclic monomial parents at n = 4..6 but fail in the repo on length-3 commutativity presentations (minimal: gate over-admits; non-minimal: both directions); E-305's walk numbers reproduce
> **Amended round 119:** the non-minimal-presentation failures (title: "non-minimal: both directions"; seed 1614 "0 of 8 after deletion") came from a harness encoding -1 as 32002; retracted as R-016, corrected by E-312. The H-020 delta part and the parallel/cyclic results stand.
*2026-11-05* · **`.venv/bin/python workshop/rounds/118/skeptic_ruledelta.py`, `skeptic_rulefeat.py` (`NSHUF=400`, 12 s), `skeptic_conv3.py sweep N 5 1700` and the P/C/N sweeps (outputs `skeptic_conv3_*.out`)** · *workshop round 118, skeptic, refereed by scholar (minor revision, answered)*

Scope: (14) 14 / 54 / 94 notLNA floating class-B rules of E-286 at widths 5 / 6 / 7, lengths <= 8; width 7 has one match per rule, so its 94 of 94 is vacuous. The delta takes only the values (1,1), (1,2); reading it from lengths <= L-1 predicts length L in 82 of 82 pairs (28 at width 5, where E-286 fitted the rule, 54 at width 6). 120 simple predictors searched: best 0.872 (baseline 0.66), but 19 of 400 label shuffles also reach 0.872 (none 0.90): no formula found, E-286's "H3/H4" not refuted-by-need at widths 5-6, untested at 7+ (widths 8-9 not run). (15) random parents n = 4..6, arrows of length <= 4, labelled Cartan and arrows only: parallel-arrow monomial acyclic (1 115 parents): 0 failures in 2 882 F + 2 881 R tilting steps; cyclic monomial (923 parents): 0 failures in 692 F + 660 R steps with a repo result, the 1 212 + 1 233 other tilting steps are refused with `CyclicDescendantsError` (E-211), so untested. Non-monomial acyclic: minimal presentation with length-2 commutativity 0 anomalies in 470 parents; minimal with an arrow-length-3 commutativity 8 anomalies in 51 parents, all E-080 kind (gate True, tilting False), 43 of 51 clean; NON-minimal presentation with a redundant length-3 relation: 74 anomaly lines in 9 of 206 parents (+229 disjoint parents), both directions; seed 1614 (n = 5): the repo fails 8 of 8 vertex/side cases with the redundant relation, 0 of 8 once it is deleted (power control). The failing step inside `isMutable`/`mutateAtVertex`/`reduce` is not located. Prior: E-105 (redundant presentations), E-080, E-258, E-286. Item 13 referee part: `theorist_steps.py` and `theorist_allJ.py` print every E-305 number after a rebuild of the 069 checkpoint (compared by printed counts, not a hash; a concurrent process shared the pickle).

---

## E-311 — T10 / code consequences, backlog items 11, 12: library docstrings now state the guard as a necessary-condition filter (inert on cyclic input), `canonicalKey`'s None key and labelled form, `allowCyclic`'s KeyError behaviour and Oppermann's hypothesis; Fosse 2305.06642 Cor. 4.6 misprint re-confirmed in the LaTeX (rows 3, 4 of the right column end n_0 + 2, not n_0 + l_0; v1 is the only version); 5 direct-caller scripts unaffected by `CyclicDescendantsError`
*2026-11-05* · **docstring edits in `quivermutation/search.py`, `fingerprint.py`, `procedure.py`; `.venv/bin/python -m pytest -q tests/test_mutation_procedure.py tests/test_procedure.py tests/test_fingerprint.py tests/test_search_soundness.py -m "not slow"` (60 passed, 4 deselected, 1 xfailed = the F-002 pin)** · *workshop round 118, toolsmith, refereed by maverick (minor revision, answered)*

Scope: docstrings only, no behaviour change. Reruns: 031/toolsmith_parallel (controls, dimcheck), 059/theorist_enddim (n = 7), enddim2 (7 8 600), 027/scholar_pairtest --hand reproduce the recorded rows exactly; 034/skeptic_outdeg3 and 027/scholar_pairtest at n = 7 are wall-clock-capped and ran on a loaded machine: they covered less (034: 7 435 / 7 805 expansions vs 8 456 recorded; 027: 4 445 / 6 269 algebras vs 9 197), agree on the part covered (034: rows exp 6820, 7424 and the J = 0 counts; 3 of 5 J != 0 rows past the cut not reproduced; 027: J != 0 fraction 1.0 % of algebras, 64/6269 vs 93/9197 recorded, every J != 0 row has a pair). No `CyclicDescendantsError` or `KeyError` in any run. The "recorded" figures were transcribed from the rounds' submissions, not re-checked against old outputs. The Fosse misprint is not new (E-275, E-285). The 'None key' count: 343 depth-7 nodes with no key in one ball (E-160). Search guard docstring: 13 key-kept steps joined by chains (E-300; 12 of 13 chains are E-297's), generation assumed, not a proof. Open for 119: whether `isMutable`/`mutateAtVertex` should refuse or minimalise a non-minimal relation input (the E-310 seed 1614 case is a ready regression test).

---

## E-308 — H-024 / H-027 / literature, backlog items 6-7: the Phi-equivariant Z-congruence half of H-024's necessity step is Ladkani 1001.4765 v1 Lemma 3.5 + Rickard + Aihara-Iyama 1009.3370 v3 Thm 2.27, with P = r^-T; E-287's generation step is closed by Hubery-Krause 1310.1907 Cor. co:complete up to two unverified sub-steps; Nikulin 1.13.3, Anick, Forre, Bruning stay UNVERIFIED
*2026-11-05* · **`workshop/rounds/117/scholar.md`, draft `workshop/rounds/117/scholar_literature_draft.md`; theorem numbers by `workshop/rounds/110/scholar_thmnumbers.py` on the LaTeX sources** · *workshop round 117, scholar, refereed by maverick (minor revision, answered)*

Scope: literature only, arXiv LaTeX sources (1001.4765 v1, 1009.3370 v3, 1310.1907 v2, 1404.5460, 1101.3233 v2, 2407.01207 v3); no journal PDFs. Referee re-matched Lemma 3.5, Thm 2.27, 2.32, 2.50(c) in the LaTeX and found the first draft's derivation reversed; corrected. Result: for a tilting complex T, C_B = r C_A r^T (Lemma 3.5, in the convention of that paper), r in GL_n(Z) (AI Thm 2.27), hence Phi_B = r^-T Phi_A r^T, i.e. P Phi_A = Phi_B P with **P = r^-T** (B ~ End(T) by Rickard). This is a second source for H-024's necessity step beside math/0610685 Lemma 3.14 (E-272); Lemma 3.5 itself was already in `research/literature/1001.4765` and E-prior (checked on 171 mutations), so only the derivation and Thm 2.27 are new. 1001.4765 has no Lemma 3.14 (section 3 ends at 3.7); nothing in the record cited it. AI Thm 2.32 (silting to tilting criterion) and 2.50(c) (Okuyama-Rickard complex tilting iff Hom(eA/eA(1-e)A, (1-e)A) = 0; (b) always silting) are matched in v3. Generation for E-287: Hubery-Krause Cor. co:complete says an exceptional sequence of length rk K_0 has C(X) = mod H; sub-steps (rigid indecomposable = shifted exceptional module; summands order into an exceptional sequence) and the primaries Crawley-Boevey 1992 / Ringel 1994 are NOT read. Bruning is the thick-subcategory classification (secondary statements 1101.3233, 2407.01207), "Th. 5.1" is a secondary number. Nikulin Cor. 1.13.3 (only 1404.5460 l.336), Anick Thm 3.1/3.2, Forre Th. 2.6: UNVERIFIED, no new source; no NO result depends on Nikulin beyond E-272's chain. The proposed H-028 (generation) was retired as a citation.

---

## E-307 — S-1 / H-026, key level, head end, even n = 10..18 (lone-3 classes): non-central classes obey K0 = min(h, n - 4 - h) (10 classes), but the self-mirror central class (h = n - 4 - h) has ONE image key at every K >= 1 (n = 14, pre-registered K0 = 5 FAILED; also n = 10, 12, 16, 18), so the even-n extension of H-026 is false; at n = 15 h = 3 the image key is constant on forward-rewrite components of the K >= 2 set (a sub-orbit result, not a class-level result)
*2026-11-05* · **`.venv/bin/python workshop/rounds/117/experimentalist_kpower.py table 14 1 5,4,3,2,1` (46 s); `... table 12 0 4,3,2`; `... table 18 5 7,6` (59 s); `... power` (about 6 min); `... orbits` (about 70 s)** · *workshop round 117, experimentalist, refereed by theorist (minor revision, answered)*

Scope: key level (Coxeter polynomial of the vertex-1 deletion), head end only, lone-3 key classes; n = 14 K >= 1, n = 10, 12 K >= 0, n = 16 K >= 3, n = 18 K >= 5 (the n = 18 run is a confirmation after the fact, not pre-registered); odd-n refits at n = 13, 15, 17. Referee re-ran the K tables at n = 10, 12, 14, 16 (same output) but not `power` or `orbits`; the pre-registration's date rests on file mtime only. Results: (1) the prediction logged in `rounds/117/experimentalist_prediction.md` (K0 = 5, 4, 3, 2, none for h = 5..1 at n = 14) held for four classes and failed for the central (5,5): one image key at every K >= 1; same at n = 10, 12 (E-146 had recorded the n = 12 (4,4) no-split as a remark), 16, 18. H-026 as worded (odd n) is untouched; its even-n extension is refuted. (2) The rival min(h, n-3-h) and the short-side reading of R2 are algebraically equal to the law wherever h < n-4-h, so they were never real rivals; floor((n-1)/2)-2, floor(n/2)-2 and h-1 fail on 7, 7, 12 of the 12 odd fits. The planted K0-1 miss is caught on 8 of 8 refits. (3) At n = 15 h = 3 the 4597 rows with K >= 2 fall into 1677 forward-rewrite components, each with a single image key (shuffled labels give about 52 mixed components at K = 3, data 0). This does not show a function of the full-move orbit (reverse edges not run) and q_S / derived class was not tested. Not done: tail end at even n, n = 16 at K = 1, 2, non-lone even classes.

---

## E-306 — T10 / H-015, backlog item 1-2: at n = 8 no key-equal derived-inequivalent LNA pair exists (conditional on F-032's quipu placement); at n = 9 the only one is the F-010 pair (36 LNAs split 18 + 18 by q_S), so a NO-capable Cartan instrument exists at n = 9; q_S is constant on 14 815 J = 0 steps in three n = 9 balls, which is guaranteed (J = 0 steps are derived equivalences), so those steps check the code and not T10; the step-8 chain's A-side corruption control is 78 of 78 rejected (author-reported, not reproduced)
*2026-11-05* · **`.venv/bin/python workshop/rounds/117/toolsmith_qsscan.py 8 9` (about 1 min); `DEPTH=4 .venv/bin/python workshop/rounds/117/toolsmith_qsball.py 3060000` (about 2 min); `DEPTH=3 ... toolsmith_qsball.py 3060000 3304000 2400230` (about 1 min); item 2 `toolsmith_s8ctl_Arest.py` (about 40 min on 4 cores, needs a rebuilt pickle)** · *workshop round 117, toolsmith, refereed by skeptic (minor revision, answered)*

Scope: all 429 LNAs at n = 8 and 1430 at n = 9, all key groups with >= 2 LNAs, invariant (signature, |det S|, q_S histogram, S = C + C^T). Balls at n = 9 of 3060000 (depth 4, 1584 nodes), 3304000 (depth 5, 4046), 2400230 (depth 3, 130); depth 3 re-run by the referee (identical), the scan re-run (identical), depths 4-5 and item 2 not re-run. Results: only 1 of 27 multi-LNA key groups splits (the F-010 group, 18 + 18; 3060000 in one half, 3304000 and 2400230 in the other, matching E-238); the cross control (386 vs 282 nodes at depth 3) has disjoint invariant sets, so q_S says NO between the halves as algebras. The walk test could not say NO on J = 0 steps (derived equivalences preserve q_S), and the only J != 0 steps in these balls (2) were already joined by chains (E-233, E-239), so no step crossing between the halves was found and the T10 premise remains untested: an instrument exists, a crossing step does not. Correction to E-300: the step-8 A-side corruptions were 78 candidates (34 done in round 114, 44 now), not 84 (rejected 78 of 78, always by the meet isomorphism; the control tests the meet iso, not the Hom conditions). Proposed (converted): does a key-kept step from the 3060000 half ever reach the 3304000 half's q_S? (depth 6 ball, about 19 000 parents).

---

## E-305 — T10 / H-015, n = 7 class 1: Hochschild cohomology dimensions HH^0..2 give YES on E-201's 13 key-kept steps and NO on a planted same-Cartan pair, and are trivial on every LNA and on the n = 9 F-010 triple, as already recorded (E-170, E-172; 2312.14699): an HH-dimension test has no power on the key-kept region (a reconfirmation plus a small addition; not a NO-capable test of the R-candidate)
*2026-11-04* · **`.venv/bin/python workshop/rounds/115/theorist_ctl.py`; `.venv/bin/python workshop/rounds/115/theorist_hh.py` (self-tests); `for n in 4 5 6 7; do .venv/bin/python workshop/rounds/115/theorist_lna.py $n; done`; `.venv/bin/python workshop/rounds/115/theorist_f010.py`; walk rebuilds `workshop/rounds/115/theorist_steps.py`, `theorist_allJ.py` (about 6 min each)** · *workshop round 115, theorist, refereed by skeptic (major revision: central result already recorded; chair narrowed it to a note, see proceedings)*

Scope: HH^0..2 dimensions over GF(32003) with the repo's presented coefficients; n = 7 class 1 (13 key-kept steps; 75 J != 0 steps of the rebuilt 23 000-expansion walk); all LNAs and duals n = 4..7; F-010 n = 9 triple 3060000 / 3304000 / 2400230 (HH^0..6); planted pairs at n = 4 and 7. Referee re-ran the self-tests, the planted pairs, the LNA sweep and the F-010 triple (same output); the two walk rebuilds (13 of 13 YES, 75 steps, 2 of 56 refused steps with child HH^1 = 1) were NOT re-run by the referee. Result: planted commutative square vs square with ab = 0 (same Cartan matrix, same key): (1,0,0) vs (1,1,1), NO 2 of 2; the LNA and F-010 values (1,0,...) are the theorem HH*(LNA) = k already recorded as E-170 / E-172 (the submission's "grep not found" was wrong). Consequence: HH dimensions cannot say NO to any key-kept step in the n <= 7 walk, nor separate the F-010 pair; the YES on the 13 steps is a consistency check with the Hom chains (E-297, E-300), not evidence about the R-candidate. HH^2 = 1 for the ab = 0 square and the "corruptions" row (numerators missing) are unchecked; whether the 2 NO children are tree quivers is not stated.

---

## E-304 — S-1 / H-026, key level, head ends: K0 = min(h, n - 4 - h) holds at n = 19 h = 5, 6 and n = 15 h = 3 (H-026's pre-registered falsifier runs, predicted 5, 6, 3); five key classes of two-3 rows (n = 13 x4, n = 15 x1) give last splits at K = 2, 1, none and >= 3 with no law (exploratory)
*2026-11-04* · **`timeout 10m` + `workshop/rounds/115/experimentalist_kloc.py run 19 5` / `run 19 6 libdel` / `run 15 3 libdel`; non-lone: `workshop/rounds/115/experimentalist_nonlone.py` (outputs `kloc_n19h5_out.txt`, `kloc_n19h6_out.txt`, `kloc_n19h6_libdel_out.txt`, `kloc_n15h3_out.txt`, `nonlone_extra_out.txt`)** · *workshop round 115, experimentalist, refereed by toolsmith (minor revision, answered)*

Scope: Coxeter key of the image of deleting vertex 1; "class" means key class (not checked to be one move orbit); head end only; n = 19 h = 5 (5344 rows, K >= 5), h = 6 (1982 rows, K >= 6), n = 15 h = 3 (4597 rows, K >= 2); K < K1 not run, so K0 is "last split on K >= K1" and in both n = 19 runs K1 = K0. Deletion code checked against `pwh.removeVertex` (0 mismatches) at n = 15 h = 3 (4597 rows), n = 19 h = 6 (1982 rows, 47 s, answering the referee) and n = 13 (2,7); not at n = 19 h = 5, (4,8), (3,6), (3,9). Result: 2 image keys at K = K0 and one key above in all three; with E-301 this makes ten fits of H-026's off-centre law (a fit, not a theorem). Non-lone key classes (exploratory, one prediction logged and it was weak): (2,7) split to K = 2 (no rows K >= 3), (4,8) 3 keys at K = 1, (3,6) no split, (3,9) 3 keys at K = 2 and 2 at K = 3, no rows at K >= 4: no law. The F-candidate stays blocked on class level, a lone-3-free law for non-lone classes, and a derivation.

---

## E-303 — T6 / H-017, n = 9 depth 5, 645 members: the key shifts the defect distribution (MI 0.0166 nats, p about 0.001 under three shuffles; E-302's "key irrelevant" is withdrawn), but key class 2 is exactly one LNA (3033030) and two other LNAs (3505000, 5050030; a reversed-walk twin pair, one independent case) show larger one-vs-rest MI, so the key effect is not separable from the source LNA
*2026-11-04* · **`.venv/bin/python workshop/rounds/115/maverick_mistat.py`** (about 10 s) · *workshop round 115, maverick, refereed by scholar (minor revision, answered)*

Scope: n = 9 only; the 645 monomial quipu members of E-283 (9 LNAs, 2 key classes; class 2 = the 45 members from 3033030); members are not independent, so the p-values are anti-conservative ("not null", not an effect size). Power: the MI test says YES on planted mode-preserving shifts (MI 0.0185 and 0.0166, p <= 0.001) and NO on an iid pooled draw (MI 0.0026, p about 0.5), where E-302's purity is blind (0.330 vs 0.333, p 1.0). One-vs-rest MI per LNA: 3033030 0.0166 (rank 3 of 9), 3505000 and 5050030 0.0176, 4444400 0.0125, the other five 0.0004-0.0040. Defect is still not a function of the key (E-283). Nothing for depth >= 6 or n >= 10.

---

## E-302 — T6 / H-017, n = 9 depth 5, 645 members, 2 key classes: modal-defect purity of the key cells equals the shuffle (0.350 vs 0.352), but purity cannot see a mode-preserving difference; mutual information key vs defect is non-null (p about 0.0005, referee), so "the key is irrelevant to the defect" is not supported; "not a function of the key" stands (E-283)
*2026-11-04* · **`timeout 10m .venv/bin/python workshop/rounds/114/maverick_defectstat.py`** (8 s) · *workshop round 114, maverick, refereed by scholar (major revision; not answered this round, onto the board)*

Scope: n = 9 only; the 645 monomial quipu members of E-283; features key, cords, path length, source LNA; members treated as exchangeable (they are not independent). Result: purity 0.350 (key) vs shuffle 0.352; (key, cords, length) 0.550 vs 0.383, so defect depends on cords and length; no cell set tried makes it a function. Referee: both key classes have mode 2, so purity is blind to their different defect distributions (class 2 has no defect 1 or 5); MI 0.0166 nats, p 0.0005, and a within-(cords, length) shuffle gives p 0.001 (referee's script, not committed). Power: the planted controls (defect = f(key), iid) do not include a mode-preserving shift, which is the case here. The submission's "E-285 candidate" label is wrong (E-285 is the Fosse literature entry). Not promoted as a finding; T6's closure proposal is deferred until the revision.

---

## E-301 — S-1 / H-026, key level, lone-3 classes: direct tail-end deletion reproduces the head tables at n = 17, 19, 21 (central class); off-centre lone-3 classes have smaller thresholds, K0 = min(h, n-4-h) on all 7 classes with a split (n = 13, 15, 17; a fit, not a theorem); E-263's "messy" (4,7) class was a writer artefact (digit-joined entries >= 10), K0 = 4
*2026-11-04* · **`TAIL=1 timeout 10m .venv/bin/python workshop/rounds/114/experimentalist_tail.py run 17 5 libdel` (also `run 19 7`, `run 21 8 libdel`; `TAIL=0/1 ... run 15 2 h=4 libdel`; `... run 13 2 h=H libdel`, H = 0..4; `... run 17 3 h=5`); E-263 audit: `.venv/bin/python workshop/rounds/114/experimentalist_hitscount.py <dir with workshop/rounds/097/experimentalist_scan15_hits.tar.gz unpacked>`, `experimentalist_hitsvs.py`** · *workshop round 114, experimentalist, refereed by theorist (minor revision, answered)*

Scope: Coxeter key of the n-1 image only; direct deletion of vertex n (matches `pwh.removeVertex(n, r, n)`, 0 mismatches); central lone-3 class at n = 17 (K >= 5), 19 (K >= 7), 21 (K >= 8, 9); off-centre classes n = 13 (h = 0..4, K >= 2), n = 15 (h = 4), n = 17 (h = 5, K >= 3); K0 read from K >= K1 tables only; n = 19, 21 and the TAIL=0 n = 15 runs not re-run by the referee; prediction file written before the runs, not independently timestamped. Result: tail tables equal the head tables up to key labels. Off-centre K0: n = 13 h = 4, 3, 2 give 4, 3, 2 (h = 1, 0: no split at K >= 2); n = 15 h = 4 gives 4; n = 17 h = 5 gives 5. **E-263 correction:** `experimentalist_scan15.py` (round 097) writes rows with `"".join(map(str, r))`, so an entry >= 10 takes two characters and `ends` mis-parses; the h = 4 files hold 440 malformed lines of 21 045, the h = 5 files none. The (4,7)/(7,4) class is clean: K = 3, 4 give 2 image keys, K >= 5 give 1 (K0 = 4); E-263's "12 image keys at K >= 5" is wrong (R-015). The (5,6) numbers stand.

---

## E-300 — T10 / H-015, n = 7 key class 1, step 8: a Hom-verified 12-edge tilting chain joins parent and child (`R4 F1 R7 F1 F4 F3` / `F1 F3 R7 R4 R3 F5`; meets isomorphic up to relation coefficients, generation assumed); with E-297's 12 chains all 13 of E-201's key-kept J != 0 steps are joined; a YES-side check with no NO case at n <= 7
*2026-11-04* · **`.venv/bin/python workshop/rounds/114/toolsmith_c1_chain.py replay 8 0 0 "R4 F1 R7 F1 F4 F3" "F1 F3 R7 R4 R3 F5"`** (the script is `workshop/rounds/113/toolsmith_c1_chain.py`; 34 s to 2 min); search `workshop/rounds/114/toolsmith_s8par.py` (4 cores, about 36 min over 5 resumed calls; balls 16.9 k / 17.2 k at depth 6 + 6) · *workshop round 114, toolsmith, refereed by skeptic (minor revision, answered)*

Scope: n = 7, class 1, step 8 only; vertex tilting edges; every edge has Hom(T,T[+-1]) = 0, a loop-free mutated vertex, K0 det +-1 and Cartan agreement; the 13/13 total rests on E-297's 12 chains, not re-verified here. Why E-297 stalled: throughput (depth 6 + 6 needed), not mathematics. Controls: B-side single-edge corruptions 77 of 78 rejected (77 by meet isomorphism, 1 by Hom; the one accepted is a valid alternative edge), 12 of 12 end swaps rejected, A-side sample 34 of 84 rejected (meet 34, Hom 2; 50 not run). The controls test the meet isomorphism far more than the Hom conditions; the Hom validity of the edges rests on the replay verifier. No NO case exists at n <= 7: the R-candidate "a key-guarded walk stays in one class" does not move.

---

## E-299 — H-026 / S-1, key level, head ends, lone-3 class: independent re-run reproduces E-296 at n = 17, 19, and the n = 21 prediction K0 = 8 holds (K = 7, 8 give 2 image keys, K >= 9 gives 1); the lower-edge cells K = 6 (n = 19) and K = 7 (n = 21) also split; a corroborated pattern at six lengths, not a law
*2026-11-04* · **`timeout 10m .venv/bin/python workshop/rounds/113/experimentalist_kthresh.py run 21 8`; `... run 21 7`; `... run 19 6`; `... run 19 7`; `... run 17 5`; `... plan N K` sizes a run** (n = 21 K1 = 8: 93 s; K1 = 7: 253 s) · *workshop round 113, experimentalist, refereed by skeptic (minor revision, answered)*

Scope: n = 17, 19, 21; one Coxeter-key class per n (lone-3, (6,7)/(7,6), (7,8)/(8,7), (8,9)/(9,8)); key level only; head-end deletions (tail by E-296's mirror equivariance, not re-tested); K <= K0 - 2 not run at n = 19, 21; not class level, not non-lone classes. Own row enumerator, Cartan builder and numpy Coxeter polynomial; 0 mismatches against the library on keys (1200 rows) and on vertex-1 deletion (1859 rows, all 330 class rows at n = 17). The "prediction logged first" is NOT independently timestamped (one commit); it is specific and refutable, nothing more is claimed.

Result: image keys at n - 1 by end stretch K. n = 17: K = 5, 6 two, K >= 7 one. n = 19: K = 6, 7 two (K = 7: 265/257), K >= 8 one (129). n = 21: K = 7, 8 two (K = 8: 522/513), K >= 9 one (257); 1292 key-class rows at K1 = 8 (include non-lone rows with the same key). Largest splitting K = 3, 4, 5, 6, 7, 8 at n = 11..21, i.e. (n - 1)/2 - 2, now six lengths; the single-key cell sizes 65, 129, 257 follow 2^m + 1, unexplained. Power: the table would have refuted K0 = 7 or 9 at n = 21 (and 6 or 8 at n = 19) by reading; no separately planted error. The n = 19 K = 7 cell that E-296 rested on one run is now a second implementation.

Consequence: H-026 moves from "three lengths" to SUPPORTED at key level. F-blockers: class level, non-lone classes, tail ends directly, a derivation of K0.

---

## E-298 — H-015 / T10: pre-registered rule for the 13 key-kept J != 0 steps, and planted controls at n <= 6 showing a Hom_K(T,T[m]) test says NO to a zero-differential T (262/262), is blind to a duplicated summand (262/262 false YES, caught only by the K0 determinant), and that no control for "leaves the class" exists at n <= 7
*2026-11-04* · **`timeout 10m .venv/bin/python -W ignore workshop/rounds/113/skeptic_homctl.py`** (seconds) · *workshop round 113, skeptic, refereed by maverick (minor revision, answered)*

Scope: all LNAs and relation duals at n = 4, 5, and 12 LNAs plus duals at n = 6 (30, 112, 120 steps); two-term T of `rounds/050/skeptic_tilt.py`; not the 13 steps, not generation. Rule (written before any toolsmith output): YES = an explicit chain with Hom(T,T[+-1]) = 0 on each edge, K0 determinant +-1, labelled End(T) Cartan equal to the next algebra, meeting in an explicit isomorphism; NO only by a derived invariant that differs, with its own power control, or a finite proof; a chain search with no meet is a bound, not NO. A Hom failure at the step itself (all 13 have Hom(T,T[-1]) != 0, E-201) is not a NO (E-212). Controls: P1 zero differential, NO on 262 of 262; P2 duplicated summand, Hom-only test accepts 262 of 262, K0 determinant 0 on 262 of 262 (E-287 already has the K0 check, so P2 is a measured false-YES rate, not a new gap); P3 wrong labelled child, NO on 506 of 506, weak (child Cartan is the repo's own output; positive control k2 == k matches 20/20, 70/70, 64/64 at n = 4, 5, 6). Mostly restates E-201, E-212, E-287; the new part is the controls. The n = 9 F-010 pair is the only candidate for a NO control for chains and hit the cap (E-212).

---

## E-297 — H-015 / T10, n = 7 key class 1: Hom-verified tilting chains join parent and child for 12 of E-201's 13 key-kept J != 0, D = 0 steps (step 8 undecided); meets isomorphic only up to relation coefficients, generation by T assumed (E-168); a YES-side consistency check, no NO case exists at n <= 7
*2026-11-04* · **`timeout 10m .venv/bin/python -u workshop/rounds/069/skeptic_c1_13.py 1 540 23000` (twice; checkpoint in /tmp); `timeout 10m .venv/bin/python -u workshop/rounds/113/toolsmith_c1_chain.py chain I 5 40000` (I = 0..12; steps 3, 8, 9: `chain I 6 150000`); `... toolsmith_c1_chain.py ctl 4 5 40000`; `... toolsmith_c1_chain.py replay 3 0 0 "R2 F3 F2 F3 F7" "F3 F5 R3 F6 R5 F3"`; `.../toolsmith_c1_k0ctl.py`** (44-290 s per step) · *workshop round 113, toolsmith, refereed by theorist (minor revision, answered)*

Scope: n = 7, key class 1, the 13 steps of E-201 (checkpoint nexp 23000, indexed 0..12); bidirectional search over vertex tilting edges, depth <= 5 per side (3, 9: 6), cap 40 000 (3, 9: 150 000). Verification uses no gate, J or key. Generation proxied by the K0 determinant (Okuyama-Rickard assumed, E-168); the meet isomorphism ignores relation coefficients; loop-freedom at every mutated vertex checked by the verifier (0 flags on 0-2, 4-7, 10-12 and on the replayed chains for 3, 9).

Result: steps 0-7 and 9-12 each have an explicit chain of 6 to 11 edges, every edge with Hom_K(T,T[+-1]) = 0 (chain maps mod homotopy), K0 determinant +-1 and labelled Cartan equal to dim Hom(T_i,T_j). Step 8 (parent and child both have parallel arrows): no meet after about 4 x 8 min (balls 5.5k / 9.8k), UNDECIDED; "13 of 13" is not claimed. Direct parent-to-child fails the Hom test in all 13 (E-201; not a NO, E-212). Controls (steps 2, 4, 5; 286 single-edge corruptions): 280 rejected, all by the meet isomorphism (alone for 120), Hom 11, impossible step 151, K0 / Cartan / loop 0; 6 accepted, each a valid tilting edge, a true YES; duplicated-summand T has K0 det 0 in 708 of 708, real T +-1 in 118 of 118; 36 of 36 end-swaps rejected. Controls for the other 9 chains not run.

Consequence: none for the record beyond E-212/E-228: with no NO case at n <= 7 this cannot refute "a key-guarded walk stays in one class"; the R-candidate stays blocked on a NO-capable invariant (n = 9 F-010 pair) or on step 8. Deeper step 8 search proposed for next round.

---

## E-296 — H-026 / S-1, key level, head ends, one lone-3 key class per n: the K-threshold law holds at n = 17 (K = 6 and K = 5 give 2 image keys, K >= 7 gives 1) and at n = 19 for K = 7 (2 keys) and K = 8 (1 key); n = 15 reproduces E-263; tail ends by a tested mirror equivariance; n = 19 rests on one run
*2026-11-03* · **`timeout 10m .venv/bin/python workshop/rounds/111/maverick_k17.py check`, `... maverick_k17.py run 15 4`, `run 17 6`; `timeout 10m .venv/bin/python workshop/rounds/111/maverick_mirror.py`** (197 s) · *workshop round 111, maverick, refereed by theorist (minor revision, answered)*

Scope: one Coxeter-key class per n (the lone-3 class, (6,7)/(7,6) at n = 17, (7,8)/(8,7) at n = 19), key level only (`lnaCoxeterKey` of the n-1 image), head-end deletions; a row with head end K >= K1 is 0^K1 followed by an arbitrary row, so n = 17 is 58 786 key computations, not 34 million rows. Tail ends are dropped by mirror equivariance (key and deletion image commute with the mirror), tested on all 16 796 rows of n = 11, 600 random rows of n = 13 and the whole n = 17 class (330 head rows): 0 failures. Referee reproduced n = 15 and n = 17 K1 = 6 exactly; `run 17 5` and `run 19 7` were not re-run by anyone (n = 19 and the n = 17 K = 5 cell rest on the author's earlier run, 518 s). No planted-error control; the NO side is the K0-1 split. Convention: K0 = largest K that still splits (E-263), transport at K >= K0 + 1.
Result: image keys at n - 1 by end stretch K: n = 15 (control): K = 5 two, K = 6 one; n = 17: K = 5 two, K = 6 two, K >= 7 one; n = 19: K = 7 two, K = 8 one. So the largest splitting K is 5, 6, 7 at n = 15, 17, 19, matching (n - 1)/2 - 2 (H-026), a fourth and fifth length at key level. Not class level, not the non-lone (4,7)-type classes (E-263: messy). The "in key class" counts of the first draft were wrong for n = 15 (527, not 358) and corrected. The count pattern 265, 129, 65 repeats across n and is unexplained.

---

## E-295 — H-015 / T10, n = 7 key classes 1 and 2: no key-kept J != 0, D = 0 step tested is Cartan-level (Z-congruence) inequivalent: 89 of 89 class-1 steps at a 45 000-expansion cap (E-201's 13 included) and 4 pickled class-2 steps; the test has no NO case at n = 7, so the guard is neither shown to stay in nor to leave its class
*2026-11-03* · **`timeout 10m .venv/bin/python -u workshop/rounds/069/skeptic_c1_13.py 1 500 45000` (3 segments of about 8.5 min, checkpoint /tmp, not committed); `workshop/rounds/111/toolsmith_c1_13_qs.py`, `toolsmith_c1_13_exact.py 0.5`, `toolsmith_c1_13_ctl.py`, `toolsmith_c1_13_ctl12.py`, `toolsmith_c1_13_ids.py`, `toolsmith_c2_inv.py`, `toolsmith_c2_box.py 1`** · *workshop round 111, toolsmith, refereed by scholar (minor revision, answered)*

Scope: n = 7, key class 1 (BFS cap 45 000 expansions; 359 distinct J != 0 Cartan steps, 89 with D = 0, all key-kept; 111 (parent, v) pairs); class 2 only the 4 pickled steps of E-147 (`rounds/043/skeptic_zero_n7c2.pkl`), checked by invariants and a box search for P (YES by exhibit; the exhaustive search does not apply, S semidefinite). Cartan level, a necessary condition only; the J = 0 premise is not tested; the 25-minute walk was not re-run by the referee (the 89 steps are identified by first-expansion index and a sha256 in `toolsmith_c1_13_ids.txt`).
Result: for each of the 89, an exhaustive search of the Phi-commutant lattice (rank 7, 10 candidate vectors, 8 isometries) finds P in GL_7(Z) with P C_A P^T = C_B; all 177 matrices are pairwise congruent (15 576 of 15 576) and each is congruent to its transpose. This is the expected same-key consequence (E-242: one key, one genus (6,1), det -4, one q_S), not an independent datum per step. The 270 key-changing steps all change (signature, det S, q_S). E-147's "Cartan matrices incongruent" for class 2 means C_B differs from R+ C_A R+^T, not non-congruence. The search says NO on its control (E-269 n = 12 group of 140: 4 of 4 cross pairs NO, 2 of 2 within YES) but has no NO case at n = 7, so it cannot separate a key-kept step here. Consequence: the R-candidate "a guarded walk stays in one class" stays blocked, and this route (Cartan level) cannot unblock it; it needs a Hom-verified chain or an invariant finer than the Cartan matrix (cf. E-212 record 6).

---

## E-294 — H-023 / T5, model M2 (formal dg algebra k<a,b,f>, free degree-1 loop f, d f = 0): the cancellation kM -> N of Prop. 7.6 is a quasi-isomorphism, proved by a filtration by g = #{bbar, fbar, theta1} that reduces it to Lemma A (E-240); a degree-0 loop with weight 3 also cancels (one parent, weight <= 12)
*2026-11-03* · **`.venv/bin/python -W ignore workshop/rounds/111/theorist_m2dtheta.py`; `timeout 10m .venv/bin/python -W ignore workshop/rounds/111/theorist_m2filt.py 12`; `... theorist_deg0.py 12`; `... theorist_lemmaA_neg.py 60 6 1`** · *workshop round 111, theorist, refereed by skeptic (minor revision, answered)*

Scope: M2 only, a formal dg algebra and NOT a Construction-2.2 model of a finite-dimensional algebra (kM has H^1 != 0); proof for all weights, machine check to weight 12 (exact mod 1000003, sign set of E-202/E-284 taken as given); Lemma A re-checked with degree -1 arrows only to weight 6 (300 instances, 16 052 cells, 0 mismatches; shared-arrow control 154 of 215). The degree-0 statement is one parent, w(g) = 3 (weights 1 and 0 trip the engine's positivity assertion), in this model, not about Thm 7.5. Not covered: M4, M5, other loop models, Hom/End(T) for M2 (infinite-dimensional). Chair re-ran `theorist_m2filt.py 12` and `theorist_deg0.py 12` (both reproduce; planted wrong grading is refused).
Result: with g(bbar) = g(fbar) = g(theta1) = 1 and 0 on the other letters, d never raises g, so the spectral sequence of the finite filtration reduces to d0 and the disjoint-alphabet Lemma A; H(I) = 0 in all 52 cells to weight 12 (true d and d0; the star-ideal control is nonzero in 37 of 66 cells). E-284's "degree-0 loops are not testable" is too strong (EXPERIMENTS.md line 62 of that entry): at w(g) = 3 the run works. H-023 stays OPEN: the cancellation for M2 does not give a derived equivalence of a finite-dimensional algebra.

---

## E-293 — H-015 / T10, n = 5, 6 guarded BFS: at n = 6 key class 0 (480 s capped walk) all 1 150 gate-admitted J != 0 steps change the Coxeter key; the other five cells have no J != 0 step; no key-kept J != 0 step seen at n = 5, 6 (silence about leaving a class, not a proof)
*2026-11-03* · **`for c in 0 1 2 3; do timeout 10m .venv/bin/python -W ignore workshop/rounds/110/experimentalist_refusal.py 6 $c 480 3 > workshop/rounds/110/experimentalist_refusal_6_$c.out & done; wait`; `.venv/bin/python -W ignore workshop/rounds/110/experimentalist_refusal.py 5 0 100 1` (exact, closed); `timeout 10m .venv/bin/python -W ignore workshop/rounds/110/experimentalist_libguard.py 6 0 500 1` (53 s)** · *workshop round 110, experimentalist, refereed by skeptic (minor revision, answered)*

Scope: guarded BFS from the LNAs and duals of each key class; n = 5 both classes closed; n = 6 classes 0-3 capped at 480 s wall-clock (27 682 to 53 788 expansions, not closed, counts depend on load); n = 7 not run. J != 0 steps occur in one of six cells only (n = 6 class 0).

Result: 1 150 gate-admitted J != 0 steps at n = 6 class 0 have a child with a different key (all fail `tiltingPlus`); 0 J = 0 steps are refused (about 570k steps; a harness sanity check); no key-kept J != 0 step at n = 5, 6. "Refused" is the script's `ck != pk`; checked against the library guard (`mutationSearchDepthFirst`, guard on/off) on 25 refused and 19 kept sampled steps: 44 of 44 agree. Reproduces E-140/E-142 with a fuller table; increment is the count, the J = 0 cross-tab and the library cross-check. Power: the 1 150 refusals are the NO where NO is true; no key-kept inequivalent child exists in the sample, so the guard's failure side is untested. Open: n = 7 class 1 (13 key-kept J != 0 steps, E-201) and record 6 of class 2 (E-212).

## E-292 — H-024 / T3/T8, n = 9..12: E-269's Z-congruence search says NO on 19 of 19 LNA pairs made inequivalent by q_S (lam 1.661..2.46) and YES on 19 of 19 within-quipu controls; each NO coincides with the q_S certificate; no two-quipu LNA pair has lam < 1.5, so the low-lam NO side stays untested
*2026-11-03* · **`.venv/bin/python -W ignore workshop/rounds/110/skeptic_qsno.py` (n = 9..12), `skeptic_ctrl.py` (slack 5 and nsol), `skeptic_lamscan.py`; independent q_S rebuild `workshop/rounds/110/toolsmith_qs.py`** · *workshop round 110, skeptic, refereed by toolsmith (minor revision, answered)*

Scope: n = 9..12; every lnaKeys group with at least 2 quipus and S of signature (n-1,1) (1, 2, 4, 12 groups; the group of 140 has equal q_S and is E-269's own pair); one cross-quipu pair per group; slack 0.5 and 5. Not covered: lam < 1.5, the Z[Phi]-module-class route, more than one pair per group.

Result: same key gives the same Phi charpoly and |det S|; q_S differs on all 19 pairs (own histogram of x^T S x mod 2 plus maverick's `disc_iso`; the toolsmith rebuilt it with exact fractions: 19 differ, the 140 pair is equal), so no unimodular P exists, by an argument not using the lattice search. E-269 says NO on 19/19, YES with exact P on 19/19 same-quipu controls (nsol 1..4 at slack 0.5). 14 of the 19 NOs have 2 to 46 candidate vectors, all failing the exact check; 5 have 0 or 1 (2, 2, 1, 5, 3 at slack 5; still NO), so for those the q_S certificate carries the NO. Minimum lam over two-quipu groups at n = 8..12 is 1.661 (E-276, E-265 redone). Consequence for H-024: power of the NO side shown at lam >= 1.661 on q_S-separated pairs; not at lam < 1.5.

## E-291 — H-024 / T3/T8, n = 12 low-lam (lam < 1.5): E-269 returns YES on the 4 testable within-quipu pairs (2 of the 6 groups have singular S, outside E-269); a planted-error control on one group (lam 1.4886) found no NO, so power at lam < 1.5 is not demonstrated (no power)
> **Amended round 119 (E-314):** "SNF(S) agrees within each group" holds for the four nonsingular n = 12 groups only; the singular group of 47 splits 14 + 33 by SNF(S). Planted power at lam < 1.5 is shown at one n = 11 group (E-314).
*2026-11-02* · **`timeout 10m .venv/bin/python -W ignore workshop/rounds/107/maverick_n12low.py 0.5 0 1 2 3 4 5`; `.venv/bin/python -W ignore workshop/rounds/107/maverick_nopair.py 3 8 12` (about 3 min; 3 members per group); planted control `workshop/rounds/109/maverick_planted.py`, `maverick_planted2.py` (about 4 min)** · *workshop round 109, maverick, refereed by skeptic (minor revision, answered)*

Scope: n = 12, the 6 lnaKeys groups with lam < 1.5; one within-quipu pair plus a self pair per group, slack 0.5. 15 groups with lam < 1.5 over n = 8..12 (1+2+4+4+4; listed in `rounds/109/maverick.md`). Planted control on group 5 only.

Result: E-269 is YES on the 4 testable pairs. |det S| is fixed by the key (S = C(1 - Phi^-1)), so it is no evidence of homogeneity; only SNF(S) and q_S are compared, on sampled members, and they agree within each group. Planted control: of the single- and two-entry +-1 perturbations of C, 8 + 149 stay in E-269's domain and all 157 are exactly Z-congruent to C (YES, so not errors); the rest leave the domain and are rejected by the test's asserts. No NO was produced, so "rigid low-lam classes" and "test too permissive" are not separated. "No certified inequivalent pair at lam < 1.5" is E-276 restated. Next: a pair inequivalent by construction inside the domain with an independent certificate (same charpoly and |det S|, different q_S; or different Z[Phi]-module class, class number first). H-024 stays SUPPORTED, its NO side untested.

## E-290 — H-023 / T5, loop case: for the single loop model M1 (degree-1 relation loop f at i, d f = ab) the cancellation kM -> N of Prop. 7.6 is proved by change of generators plus Kunneth, and the mutation T = P_j + cone(P_i -> P_j) has Hom(T,T[m]) = 0 for m != 0 and the Cartan matrix of A; M2, M4, M5 not covered
*2026-11-02* · **`.venv/bin/python workshop/rounds/109/theorist_dtheta.py`, `theorist_m1free.py` (under 1 s), `theorist_m1hom.py`** · *workshop round 109, theorist, refereed by experimentalist (minor revision, answered)*

Scope: one algebra, M1 = kQ/(ab) with a degree-1 loop letter; Hom computed for m = -3..3; nothing for degree-0 loops (excluded by Oppermann).

Result: all three hypotheses of Lemma A fail for a loop letter f at i: (i) d_1 theta is not a single quadratic monomial (linear term b-bar), (ii) X1, Y and the Theta letters are not disjoint, (iii) D != 0 on a spectator letter. Replacing generators (b-bar = pi_1 - theta_2 v + v f-bar, c = vu - pi_2, triangular) gives T(V) = T(f-bar,u,v) * T(E) with E contractible, so I is acyclic by Kunneth and H^0(N) = A. The 52-cell check (weight <= 12, 0 mismatches; a planted extra survivor gives 14 of 33 mismatches) tests only the dimension count of stage 1. Hom control: Hom(T,T[m]) = 0 for m != 0, Cartan [[1,1],[1,2]] = A's; 4 of 6 wrong cone placements give nonzero Hom, so the test says NO. T generates (P_i = cone(P_j -> X)[-1] in thick(T)). End(T) = A is by hand, not machine-compared (the repo refuses this cyclic D(i)). UNVERIFIED: N ~ A in all degrees (Anick-type), Anick/Forre numbers, journal version of Oppermann's Def. 3.2 signs. Prior: E-284, E-279 (failed monomial premise, M1 to weight 12).

## E-289 — H-027 / T10, n = 5, 6, 7: along every shortest E-287 tilting path B_n -> A_n (4, 5, 6 paths; 12, 20, 30 steps) the E-187 gate `mutationIsPossibleAtVertex` admits the matching-side step and its reduced result equals End(T') (canonicalKey, 62 of 62), although the intermediate End(T) are not LNAs; nothing is claimed about the Coxeter-key guard
*2026-11-02* · **`timeout 10m .venv/bin/python workshop/rounds/109/toolsmith_pathaudit.py 6` (and 5, 7; n = 7 cones 2m38s, audit 35 s), `.venv/bin/python workshop/rounds/109/toolsmith_relcheck.py 6`** · *workshop round 109, toolsmith, refereed by scholar (minor revision, answered)*

Scope: n = 5, 6, 7; shifts <= 7; first-depth A_n hits (depth 3, 4, 5), shortest paths only; generation (Bruning) UNVERIFIED; labelled presentations, thin triangular End(T).

Result: only B_n and A_n are LNAs along the paths; the intermediate End(T) are not (a commutative square, or two arrows into one vertex), none gentle. At all 62 steps exactly one side (right at 9/16/25, left at 3/4/5) is gate-admitted and reproduces End(T') (identity reading, not the dual). Of 124 (step, side) cells: 62 matching, 38 gate-True with a non-matching result (35 left, 3 right), 24 gate-False; so the gate is not a test of "this neighbour is tilting". Control: at B_6 the gate refuses 4 of 12 cells and admits E-282's 8 (B_5: 6 of 10; B_7: 9 of 12). The key-kept column (62 of 62) is implied by derived equivalence and is not evidence about the guard; no key-refusal control was run. n = 7: no A_7 at depth <= 4, first hits at depth 5. Consequence: the R-candidate "a key-guarded walk stays in one class" is not touched; it still needs a key-refusal control (a J != 0 step).


## E-288 — T7 / H-010, stepped-chain control: no lowering control found for a start-gap-2 pair at k <= 4, margin <= 2 (5 non-vacuous gap-2 patterns, none below base; 4 vacuous), so the (8:4)(10:4) two-bystander shape stays uninformative and k = 6 was not run (no power)
*2026-11-02* · **`timeout 10m .venv/bin/python workshop/rounds/107/experimentalist_chain.py` (key cells about 73 s; output `experimentalist_chain_out.txt`)** · *workshop round 107, experimentalist, refereed by theorist (minor revision, answered)*

Scope: stepped chains of start-gap 2 (8, 10, 12) at lengths 3-5, k <= 4, margin <= 2; 18 patterns listed, 3 not evaluated, 4 run-of-three controls, 11 evaluated: 4 vacuous (reach no LNA), 5 non-vacuous gap-2 (4 base -> base, one (8,4)(10,4)(11,5) goes 3 -> 4, above base), 2 near-runs with a gap-1 start. Counted by pattern, not by cell. Consecutive-start runs do lower overlap (2 -> 0, 3 -> 2, 4 -> 3), so the harness can say YES.

Result: no gap-2 pair lowered. This is "uninformative", not "negative": E-230/E-241/E-260/E-271's "overlap stays 2" still has no control that can fail. The overnight proposal (k = 5 margin 1, hours) is not approved. No conjecture logged.

## E-287 — H-027 / T10, n = 5 and 6: A_n is reached from B_n by 3 (n = 5) / 4 (n = 6) single-summand exchanges of rigid K0-unimodular complexes, End(T) = A_n verified as a thin-triangular algebra for every hit (7 of 7, 9 of 9); none at depth <= 2 (n = 5), <= 3 (n = 6); generation UNVERIFIED
*2026-11-02* · **`timeout 10m .venv/bin/python workshop/rounds/107/toolsmith_cones.py 6` (35 s), then `.../toolsmith_tiltsearch.py 6 5 7 3` (15 s); n = 5: `toolsmith_cones.py 5`, `toolsmith_tiltsearch.py 5 4 7 8`** · *workshop round 107, toolsmith, refereed by skeptic (minor revision, answered)*

Scope: all single-summand exchanges (any indecomposable replacing one summand, not only vertex-local arrow cones, not only LNA End) among the 20 (n = 5) / 30 (n = 6) exceptional objects of D^b(B_n) (the D_n roots, closed under cones), shifts <= 7 (used <= 3, <= 4), depth <= 4 (n = 5), <= 5 (n = 6). Tilting test = round-050 chain-map `homdim`, independent of the move set: Hom(T,T[m]) = 0 for m != 0, n summands, unimodular K0. Generation (Bruning) is cited from memory, UNVERIFIED, so the hits are "rigid, n summands, K0-unimodular complexes with End = A_n". Exchanges are not checked to be silting-order mutations (say "tilting exchange"). The algebra check is thin-triangular (Cartan match, permutation, consecutive-arrow composites), not a full isomorphism of quivers with relations. n >= 7 not run; the repo's gate is not used.

Result: first hit at depth 3 (n = 5: 2 hits, 5 more at depth 4) and depth 4 (n = 6: 2 hits, 7 more at depth 5); 1745 complexes reached at n = 6. Controls: depth 1 gives E-282's 8 vertex-local exchanges plus 2 non-vertex-local, the two silting-only ones absent; 2654 of 2664 (n = 6) candidate pairs rejected as non-tilting. Consequence: H-027 is answered YES for multi-step exchanges at n = 5, 6 (E-282: one-step vertex-local NO). Consistent with E-280: the paths leave the gate-limited LNA moves (intermediate End not checked to be LNAs); it does not show the E-187 gate wrong.

## E-284 — T5 / H-023, loop case: in ten hand-sized dg models with loops of degree 1, 2 or 3 at the mutation vertex (plus a no-loop control) the cancellation kM -> N of Prop. 7.6 is a quasi-isomorphism through weight 12 (M1-M6) or 9 (M7, M7b, M8A, M8B); a computation, not a proof; Lemma A's monomial premise is false in these models
*2026-11-01* · **`timeout 10m .venv/bin/python workshop/rounds/106/theorist_loopfilt.py` (35 s), `.venv/bin/python workshop/rounds/106/theorist_loopfilt2.py` (about 1 min)** · *workshop round 106, theorist, refereed by skeptic (minor revision, answered)*

Scope: ten explicit loop parents (M1-M5, M3b, M7, M7b, M8A, M8B) plus the no-loop control M6, one mutation vertex each, homogeneous weight <= 12 (M1-M6) or <= 9 (M7, M7b, M8A, M8B), every (source, target, degree) cell, exact linear algebra mod 1000003. Loops of degree 1 (also two at i) and degree 3; the sign set `last = -1` (`last = +1` fails d^2 = 0, so it is not a dg structure). Degree-0 loops are not testable (negative weight, infinite truncation); a d(phi) with no A-path term not tried.

Result: in every model d^2 = 0, the Theta ideal I is closed and H(I) = 0 in every cell, so kM -> N cancels as Prop. 7.6 needs. Controls that say NO: a closed ideal of the star letters has H != 0 in 7 cells; the closed near-miss "I plus the star letter a*" (M1, weight <= 9) has H != 0 in 5 cells; the flipped-sign variant C1 is not a dg ideal (399 non-closed cells), kept as a closure check only. Three other near-misses gave H = 0 and are not discriminating. Lemma A's monomial premise is false here: d(f a^-1) contains the bare generator b. So the statement holds on these models while our proof route does not. Consequence: H-023's loop joint is "partial YES by computation"; the degree-0 loop case and a proof stay open.

## E-285 — Literature, H-027 / H-024: every theorem number cited at E-275/E-280 matches the LaTeX (Fosse 2305.06642 v1 Thm 4.2, Cor 4.3, Thm 4.5, Cor 4.6; 2602.04571 v1 Prop 2.3; 2609.39536 v2 Thm 4.2, 7.2); the Cor. 4.6 right-column misprint is real (rows 3, 4 print n_0 + l_0 where n_0 + 2 is forced; as printed 3 676 inadmissible, corrected 0 failures); A_n ~ B_n computed n = 4..12, general n >= 5 by the cited theorems
*2026-11-01* · **`.venv/bin/python -I workshop/rounds/106/scholar_cor46.py` (about 3 s); `.venv/bin/python -I workshop/rounds/106/scholar_thmnumbers.py FILE.tex 4.6 4.8`** · *workshop round 106, scholar, refereed by experimentalist (minor revision, answered)*

Scope: LaTeX e-prints only (2305.06642 v1, 2602.04571 v1, 2609.39536 v2), PDFs not opened, no journal version sought. The A_n ~ B_n equivalence is computed (quipu isomorphism by Thm 4.2) for n = 4..12; every n >= 5 rests on Thm 4.2, Lemma 4.4 and Thm 4.5 as cited, not re-read beyond Fosse. The misprint check uses 2 253 random admissible inputs per row, independent of the engine behind E-275.

Result: numbers and statements match; planted numbers 4.8, 4.9 find nothing (the check can say NO), the as-printed Cor. 4.6 is caught. E-218's title "equivalent only at n = 9, 10" is superseded (R-014); E-247 only inherits its scope. The referee reproduced the script exactly.

## E-286 — T4 / H-020, width-5 class-B rules (E-266): the first step adds exactly one arrow (112 of 112 matches at width 5, 162 of 162 at width 6, 94 of 94 at width 7); the relation-count delta of the middle algebra is constant per rule at width 5 ((1,1) for 8 rules, (1,2) for 6) and fits 14/14 by "added window relations - 1", but that rule fails at widths 6 and 7; no width-independent one-step relation rule
*2026-11-01* · **`.venv/bin/python workshop/rounds/106/skeptic_midrule2.py`, `.../skeptic_midrule3.py` (about 2 s each)** · *workshop round 106, skeptic, refereed by theorist (minor revision, answered)*

Scope: the 14 notLNA rules among the 24 floating width-5 rules of E-266 (8 matches each), then widths 6 (54 rules, lengths 7, 8) and 7 (length 8); relation count from the engine, with an independent minimal-relation count dim I - dim(JI+IJ) equal in 112 of 112 cases; whether the engine's relations generate the true ideal is unchecked. The window-pattern rule was found after seeing the data and tested out of sample.

Result: width 6 gives 84 hits and 78 misses of 162, width 7 gives 12 hits and 82 misses of 94, so the width-5 fit is not a law. Controls with seen rows: the rule-keyed table 70/0 on length 8, the same with 2 rules' deltas swapped 60/10 (rejected), the (k) and constant baselines 40/30 (rejected). Consequence: H-020's H3 (completeness) and H4 (mechanism) are not closable on the B rules; T4's last item is "narrowed only".

## E-281 — H-024 control, n = 9..12: the E-269 Z-congruence search finds P for all 6 mixed-digit derived-equivalent pairs of E-275 (lam 2.24..2.63), still NO on 4 of 4 certified-inequivalent cross pairs of the n = 12 group of 140, and YES on 11 within-quipu pairs at lam 1.18..1.46 with the lam > 1 fix (one pair per group, n <= 11)
*2026-11-01* · **`timeout 10m .venv/bin/python -W ignore workshop/rounds/105/maverick_mixed.py mixed` (about 3 min), `... ctl` (about 40 s), `workshop/rounds/105/maverick_lowlam.py test` (about 2 min)** · *workshop round 105, maverick, refereed by skeptic (minor revision, answered)*

Scope: the 6 E-275 pairs (n = 9, 10, 11, 11, 12, 12), slack 0.5 and 30, one pair each; NO control = 4 cross pairs of the n = 12 group of 140, slack 0.5 only (E-269 ran 9); float majorant, bound n-2+lam+1/lam+slack asserted equal to the old numeric value to 1e-6 (E-276). The lam > 1 fix is NOT exercised by the 6 mixed pairs (lam 2.2389, 2.2966, 2.5957, 2.4754, 2.6280, 2.6091: the old `> 1.5` would also have worked); it is exercised only by the separate low-lam runs (11 groups n <= 11, lam 1.1763..1.4580, one within-quipu pair each, run after the review, YES expected, same quipu key; the old threshold raises IndexError at lam 1.1763 and 1.2304). The 6 n = 12 low-lam groups were not run.

Result: pre-registered YES on all 6 mixed pairs confirmed: exact P with P C_a P^T = C_b, |det P| = 1. The 4 cross pairs stay NO (12 lattice vectors, 0 isometries, as E-269). NO power at lam < 1.5 is untested (no certified-inequivalent pair there). Consequence: the H-024 necessity step is not contradicted by a derived-equivalent pair with different digits; the 9 Cartan-level NOs stand. The referee's correction (the submission first said the six pairs had lam < 1.5; they do not) is built in.

## E-282 — H-027 / T10, n = 5 and 6: no vertex-local single-summand exchange of B_n (right or left) has End(T) with the Cartan matrix of A_n, by an independent Hom(T,T[m]) test; the 7 rebuilt n = 9 key-kept J != 0 edges of E-268 are silting, not tilting (Hom(T,T[-1]) != 0)
*2026-11-01* · **`timeout 10m .venv/bin/python workshop/rounds/105/toolsmith_tiltA6.py` (3 s), `... toolsmith_tiltA6.py 5`, `... toolsmith_tilt8.py` (2 s)** · *workshop round 105, toolsmith, refereed by skeptic (minor revision, answered)*

Scope: exchanges from the tilting complex B_n itself (B_6 = (0,0,3,0) vs A_6 = (5,0,0,0); B_5 = (0,3,0) vs A_5 = (4,0,0)), one step, vertex-local (one summand replaced by its minimal arrow approximation); the Cartan comparison with A_n is a necessary condition only; multi-step and non-vertex-local mutations not covered. n = 6: 10 complexes (5 right, 5 left, gate-refused ones included), 8 tilting, 2 not; n = 5: 8 complexes, 6 tilting, 2 not. Part 2: n = 9, 7 of the 8 E-268 edges (E-254 one A edge, E-244 six B edges); the E-239 depth-5 B edge not rebuilt.

Result: none of the tilting steps has A_n's Cartan matrix, so H-027 is not answered by a one-step exchange from B_n; it stays OPEN. The test is rounds/050 `skeptic_tilt.stepTest` (E-161), independent of `tiltingPlus`, the gate and E-187; it agrees with the gate on 281 of 281 right steps over all LNAs n = 4..6 (consistency, not independent power); power: wrong shift and repeated summand on A_3 rejected, known tilting steps accepted, known non-tilting steps (right k = 5 at B_6) rejected. Part 2: all 7 edges have Hom(T,T[-1]) != 0, Hom(T,T[1]) = 0, det H = det Cartan, H = Cartan(child)^T: silting not tilting (Aihara-Iyama Thm 2.32), so the key-kept J != 0 edges are not certificates of derived equivalence by the tilting criterion; this repeats the pattern of E-161, E-174, E-184 and does not show they leave the class.

## E-283 — T6 / H-017, n = 9, depth 5: the defect (relations - cords) of a monomial quipu member is not a function of the Coxeter key (1..4 with cords >= 1; 1..5 counting the 61 of 645 members with cords = 0); constancy on the E-203/E-221 filter is made by the filter
*2026-11-01* · **`for n in 3033030 3345000 3455000 3505000 4444400 4550400 5040330 5050030 5504030; do timeout 10m .venv/bin/python workshop/rounds/105/experimentalist_defect_census.py collect $n; done` (39 s for 3033030, 74-126 s for the others), then `... analyse`** · *workshop round 105, experimentalist, refereed by theorist (minor revision, answered)*

Scope: n = 9 only; the 9 LNAs outside every quipu class; forward walk depth 5, both orientations, guard on; all monomial quipu members reached, any path length; 645 members, only 2 Coxeter-key classes occur, so the census has two degrees of freedom. Key class (1,1,0,0,...): 600 members, defect {1:70, 2:200, 3:166, 4:156, 5:8}; class (1,1,-2,-2,...): 45 members, {2:26, 3:6, 4:13}. With cords >= 1 (584): class 1 {1:70, 2:200, 3:152, 4:118}, class 2 {2:26, 3:6, 4:12}. No depth 6, no n >= 10.

Result: H-017's "defect constant per key class" is NO on this data, with a planted-error control that says NO (one flipped defect) and a planted defect = f(key) that says YES; the shuffled-label control has no power with two classes. The minimum defect is not even constant inside the big class (1 for seven LNAs, 2 for 4444400). The 36 defect-1 members of E-203/E-221 reproduce.

## E-280 — Literature, T7 / H-010, S-1 / H-026: no source found by arXiv title/abstract search states the Catalan factorisation, the K-threshold law or the orbit count n 2^(n-5); the gate part of the single-mutation rule is published for gentle LNAs only (n = 3..9, 3 168 cells agree); Fosse Cor. 4.6 makes A_n and B_n derived equivalent for every n >= 5, so "known only at n = 9, 10" (E-218, E-247) is too weak, while orbit(B_n) does not contain A_n (computed n = 6..17)
*2026-10-31* · **`timeout 10m .venv/bin/python workshop/rounds/103/experimentalist_gentle_gate.py 9` (3 s); `.../experimentalist_fosse_check.py`; `.../experimentalist_arxivq.py`** · *workshop round 103, experimentalist, refereed by skeptic (minor revision, answered)*

Scope: arXiv only (API title/abstract search, 19 queries, ~75 titles seen, 5 sources opened as LaTeX); "not addressed" is NOT a claim of absence from the literature (no full text, zbMATH or OEIS: OEIS returned 403). Theorem numbers are counted from LaTeX counters, PDFs unchecked; the referee found and the author corrected two: 2609.39536 Thm 7.1 is a definition, the theorem is 7.2; 2602.04571 Prop 2.1 is 2.3 and counts ideals without idempotents (C_n), not LNAs (C_{n-1}).

Result: (1) Deng-Geng-Liu arXiv:2609.39536v2 Thm 4.2(3) and 7.2: their existence criterion equals the repo LEFT gate (mirror = RIGHT gate) on all 3 168 gentle LNA cells, n = 3..9; the crossed pairing fails on 25-50% of cells (the check can say NO, but orientation is a convention and the repo side is near-tautological per the referee). Nothing for r_v >= 3 or for the image part of the rule. (2) Catalan factorisation, K0 law, n 2^(n-5): not addressed; adjacent facts only (Dyck paths 2602.04571; LNA counts 1910.01494). (3) Fosse 2305.06642 Cor. 4.6 (with r = 0, n_0 = n-3, l = 3): A_n ~ B_n derived equivalent for every n >= 5; the printed table confirms n = 6, 7, 8 only. orbit(B_n) under orbit+free+mirror moves lies in class D_n and omits A_n at n = 6..17 (n = 17: 69 632 = 17 * 2^12, run in round 103); for n >= 18 the claim rests on "A_n has no move and moves are invertible", invertibility not re-proved. So n 2^(n-5) is a move-orbit size, not a class size. Table row counts 1, 1, 1, 2, 2, 4, 6, 11 match `allQuipusOfOrder`.

Consequence for the record: the scope wording of E-218 and E-247 ("equivalent only at n = 9, 10") is superseded by this entry: A_n ~ B_n for all n >= 5 (Cor. 4.6), not joined by moves. Not an error in a count.

## E-279 — Literature, T5 / H-023: for a Construction-2.2 model of a finite-dimensional basic algebra, a loop of degree >= 1 at i forces i onto an oriented cycle of Q0 (341 random parents, degree <= 3 or 4, 0 violations), so a library step never reaches Step 4 of Def. 3.2; no cited theorem excludes such loops; what fails is Lemma A's monomial "D theta = xy" for loop letters
*2026-10-31* · **`timeout 10m .venv/bin/python -W ignore workshop/rounds/103/theorist_loopmodel.py 1 150 3` (seeds 1, 2 with N = 150, KMAX 3; seed 3 with N = 60, KMAX 4; under a minute each); `.../theorist_loopdeg.py`; `.../theorist_cycsweep.py 1 300`** · *workshop round 103, theorist, refereed by toolsmith (minor revision, answered)*

Scope: one step, algebra level; chains through H_0 (E-249) are not covered. Proof for dg models from Oppermann's Construction 2.2 only. `theorist_loopmodel.py` is independent of the library: minimal projective resolutions of the simples over F_32003, dim Ext^{m+1}(S_a, S_b) read as degree-m arrows a -> b; parents are random multigraphs with parallel arrows, cyclic and acyclic, monomial, commutativity and linear relations (341 parents, 19 skipped for module dimension > 600; > 1300 loops of degree >= 1, all on cyclic parents). The library sweep (2 x 300 monomial parents, n = 3, 4) is monomial and its default refusals follow from the gate by construction: it is not evidence for the lemma. Sources: Oppermann 1504.02617v1 Thm 1.1, Prop. 7.6; Aihara-Iyama 1009.3370v3 Thm 2.31, 2.32; Keller math/0601185v5 Thm 3.12 (as restating Rickard; Rickard's own theorem unread, UNVERIFIED).

Result: (1) every degree-m >= 1 generator a -> b has a path a -> b in Q0 (m = 1: d phi is a relation; m >= 2: d phi is a nonzero cycle of smaller generators), so a loop of degree >= 1 at i puts i on a cycle, D(i) is cyclic, `mutateAtVertex` refuses and the search never expands it; E-235's "no loop at i" is automatic for library steps. (2) None of Oppermann Thm 1.1 (only degree-0 loops excluded), AI 2.31/2.32 or Keller 3.12 has a loop or cycle hypothesis. (3) The failing hypothesis is our Lemma A: for a loop phi, d_1 of the cancelling letter phi alpha^-1 is not a monomial (E-240 / E-235 control). That is a gap in our proof, not in Oppermann's printed Prop. 7.6, whose loop case has a two-sentence proof. A counterexample would be a J = 0 step with i on a cycle whose `allowCyclic=True` child is not derived equivalent; the library cannot produce one reliably (E-277: `KeyError` in 394/495 and 401/491 of sweep calls; E-193 vertex-simple paths). Open: carry out the two-stage filtration for Prop. 7.6 with loops; the H_0 chain.

## E-278 — Literature, T5/T10 / H-023, H-015: the Anick Th. 3.1 / 3.2 and Forre Th. 2.6 numbers of E-273 recur in Efrat arXiv:2604.25789v1 (joint tag 3.1+3.2), a second secondary source, so UNVERIFIED stays; for a J != 0 step, Aihara-Iyama Thm 2.32 gives only the silting-not-tilting criterion and CKL 1305.2576, Dugas 1110.1679 do not address derived equivalence of End(T)
*2026-10-31* · **no script run (statements read in LaTeX; grep strings listed in `workshop/rounds/103/scholar.md`)** · *workshop round 103, scholar, refereed by maverick (minor revision, answered)*

Scope: arXiv LaTeX of six papers, statements only. Efrat is secondary and not shown independent of Gartner 1212.2118 (it cites Gartner 15 times, though not at the Anick sentence l.929-930, which cites Anick82 and Forre11 directly); its tag is the joint "Th. 3.1 and Th. 3.2". The sources state the criterion for the free algebra, not path algebras over a semisimple base; that transfer is not checked, and Efrat's tau-grading hypothesis (non-negative weights, relations of positive tau-degree) is not checked against E-235's letters. The J != 0 part is a negative search over three papers (AI, CKL, Dugas) on a thin index: 0 hits is not absence; AI and CKL were grepped, not read in full. Anick 1982 and Forre 2011 are not on arXiv.

Result: numbers move from "Gartner only" to "two secondary sources agree" (also 2106.03675v2 for Th. 3.2); recommendation: keep UNVERIFIED with the note "2 secondary sources". Derived equivalence after a J != 0 step: not addressed by any source read; a J != 0 step is silting-not-tilting (AI Thm 2.32), so Keller's equivalence is unavailable for End(T). Next-round idea (maverick, optional): search Cartan data of small silting-not-tilting pairs for a derived-equivalence counterexample.

## E-277 — Literature, T5/T10 / H-023, F-002: the worked examples 2112.08129 Ex. 3.1, 1504.02617 Ex. 4.1, 4.2 reproduce in the library (printed finals hand-typed); Ex. 3.2 (cyclic D(1)) does not: with `allowCyclic=True` it is a `KeyError`, not a loop; Sect. 6 only steps 1-2 compared (n = 3, 4)
*2026-10-31* · **`timeout 10m .venv/bin/python workshop/rounds/102/toolsmith_litex.py` (32 s, identical on re-run by the referee); `.../toolsmith_isoNO.py`** · *workshop round 102, toolsmith, refereed by experimentalist (minor revision, answered)*

Scope: repo copies of the LaTeX (2112.08129v2, 1504.02617v1); example numbers are the author's count of `\begin{example}`. Printed finals of Ex. 3.1/4.1/4.2 are hand-typed from the figures; Ex. 3.1 re-runs the existing `test_paper_example_acyclic`. Oppermann's dg degrees are not represented in the library (only degree 0 compared).

Result: (1) Ex. 3.1, 1504 Ex. 4.1 and 4.2: gate True, J = 0, key kept, reduced result equals the printed final (4.2: exactly its degree-0 part). Wrong-side input (repo `left`) is refused by gate and by key guard, so these agreements discriminate. (2) Ex. 3.2 (cyclic D(1)): library refuses (`CyclicDescendantsError`, E-211/E-222); with `allowCyclic=True` it crashes with `KeyError: (0, (2, 1, 0))` (procedure.py l. 221), already so at 3eda051. **F-002's text ("adds a loop on i*") and the `mutateAtVertex` docstring ("allowCyclic=True restores the old behaviour") are stale.** (3) Sect. 6, A_{2n,3} -> kA_2 (x) kA_n, n = 3, 4: steps 1-2 agree with the pictures by eye; a BFS finds a 5- resp. 12-step admitted (gate, J = 0, key kept) path to the 2 x n rectangle (the search's, not the paper's); `isoTo` says NO on three key-equal non-isomorphic targets (toolsmith_isoNO.py). (4) Oppermann Section 4 prints no loop of degree >= 1 and no cyclic D(i); such loops occur only in the theorem-level Sections 5-6. Open: the paper's full Sect. 6 sequence; whether the printed Ex. 3.2 answer is itself right.

## E-276 — Literature, T3/T8 / H-024: E-269's search bound is exactly n - 2 + lam + 1/lam (plus slack) for every lam > 1, so the "NO for lam < 1.5 untestable" gap is a missing-input gap; Salem lists below 1.3 are secondary (complete to degree 44); census at n <= 12 matches the 2 values with a source read (1.176281, 1.230391)
*2026-10-31* · **`timeout 10m .venv/bin/python workshop/rounds/102/skeptic_bound.py`, `.../skeptic_salemcensus.py`, `.../skeptic_cross.py` (identical on re-run by the referee)** · *workshop round 102, skeptic, refereed by toolsmith (minor revision, answered)*

Scope: hand derivation + numerical check on 450 LNA Cartan matrices (a = b) and 160 cross pairs a != b at n = 9..12 (0 violations; max error 8.5e-13; cross pairs need k in -40..40 for lam near 1.2). Literature: 2409.11159 v3, 2008.10965 v2 (LaTeX); Mossinghoff's lists unreachable, Flammang-Grandcolas-Rhin 1999 and Mossinghoff-Rhin-Wu 2008 not read (completeness to degree 44 is secondary, UNVERIFIED). One representative per `lnaKeys` group, assumed to carry the group's Phi. Search cost for small lam not measured (no cypari2).

Result: (1) the code's BOUND equals tr(H^-1 S) + max_t [t^2 + t^-2] + slack = n - 2 + lam + 1/lam + slack; no lam-specific table enters, so E-269 needs no published Salem bound. (2) Lehmer's 1.176281 is the smallest known Salem number (2409.11159, 2008.10965); 2008.10965 Prop. 1 gives 1.230391 (degree 10), matching the repo for n = 10, 11. The census has 10 Salem factors below 1.5; the other 8 are not source-checked. (3) `maverick_iso140.py` l. 16 (`> 1.5`) must be lowered before any lam < 1.5 test. Open: the actual NO test at lam < 1.5 (needs a certified-inequivalent pair, none at n <= 12), exact integer form of the bound.

## E-275 — Literature, T3/T8 / H-024: among the sources read, mixed-digit derived-equivalent LNA pairs occur only in Fosse 2305.06642 (Cor. 4.6, 8 algebras; 2 of the 8 are misprinted); 6 explicit pairs at n = 9..12, 48 pass the Cartan-level tests (positive controls); "rank >= l_p+2" is Nikulin Thm 1.14.2, Cor. 1.13.3 stays UNVERIFIED
*2026-10-31* · **`timeout 10m .venv/bin/python workshop/rounds/102/scholar_mixedpairs.py`, `.../scholar_table.py`** · *workshop round 102, scholar, refereed by theorist (minor revision, answered)*

Scope: conclusions for the sources read only: Fosse 2305.06642 (LaTeX), Ueda 2302.02880, LMR 2112.15587, Ladkani 0911.5137, Dong-Lin-Ruan 2203.15735; not read: Happel-Seidel, Bobinski-Geiss-Skowronski (not on arXiv), Nikulin 1979, Ladkani math/0610685 Sec. 4. Theorem numbers by LaTeX counter order, not an engine. Cor. 4.6 applies within l_i >= 3, almost separate relations. The referee reproduced the 48/48 Cartan re-run; the misprint arithmetic and the Thm 1.14.2 statement check against the LaTeX; the table script and the 611-algebra admissibility count were not re-run by the referee. PDF check of the misprint outstanding.

Result: (1) Mixed-digit pairs (>= 2 distinct nonzero relation lengths): Fosse Cor. 4.3, Thm 4.5, Cor. 4.6; the others read give radical powers only. (2) Cor. 4.6 as printed has last length `n_0 + l_0` in 2 of 8 algebras (ends at vertex n+1, off the line: 1222 of 4888 members inadmissible); with `n_0 + 2` all 8 are admissible LNAs with the source's `coxeterKey` and the set equals `classPreservingOrbit` for all 611 mixed LNAs at n = 9..12. (3) Six pairs (n = 9, 10, 11, 11, 12, 12) listed in the submission; 48 pairs pass Phi charpoly, S signature, det S, discriminant-form tests (YES expected; no NO power; Z[Phi]-module search not run, cypari2 missing). (4) The single bound "rank >= l_p+2 => class = genus" is Nikulin Thm 1.14.2 (a)+(b) (restated in 2003.08914, 2202.08030), where (a)+(b) is weaker than a single bound at p = 2; E-267/E-265's "Cor./Prop. 1.13.3" is not matched in any source read. Open: E-269 on the mixed-digit pairs (cheap next step; positive control for H-024).

## E-274 — Literature, T3/T8 / H-024: independent Cartan-level NO tests for LNAs (HH*, q-Cartan det, unimodular class) give nothing beyond E-269; 10 literature-certified derived-equivalent pairs at n = 9..12 (all radical powers) pass the char-poly and Phi-module tests, and the E-269 search says YES on the 3 with S of signature (n-1, 1)
*2026-10-31* · **`timeout 10m .venv/bin/python workshop/rounds/101/maverick_litpairs.py`, `.../maverick_litiso.py` (each < 1 min, re-run by the referee with identical numbers); `maverick_find.py`, `maverick_find2.py`, `maverick_no.py` (census at n = 10..12, NO control)** · *workshop round 101, maverick, refereed by skeptic (minor revision, answered; small-lam NO control only partly possible)*

Scope: 10 pairs from Ueda 2302.02880 Cor. 1.3 / 1.6 and Ladkani 0911.5137 Cor. 1.2 (A(mn, m+1) ~ A(mn, n+1)), n = 9..12, ALL radical powers: no mixed-digit positive control. q_S is vacuous on 7 of the 10 pairs (|det S| <= 1 or det S = 0). The E-269 search was run with its Salem threshold lowered 1.5 -> 1.05 (referee: harmless, it only selects which eigenvalue plays lam). Theorem numbers by counting `\newtheorem` environments in the LaTeX (no engine). Not read: Happel-Seidel, Lenzing-Meltzer-Ruan, Bobinski-Geiss-Skowronski, Bocian-Skowronski; AAG (gentle only, not rechecked).

Result: (1) the necessity step of H-024 is supported by Ladkani math/0610685 Cor. 3.13, Lemma 3.14, Cor. 3.15 (posets; extension to finite-global-dimension LNAs is a one-sentence argument of ours, see E-272). (2) Among HH* (= k for every LNA, F-019), the Bessenrodt-Holm q-Cartan determinant (= 1, unitriangular) and the unimodular class (Bessenrodt-Holm Thm 2.2) there is no independent second NO on LNAs. (3) The 8 pairs of E-259 already have an independent NO from the quipu theorem. (4) The 10 pairs pass; E-269 says YES on 3. Small-lam NO control: a census of all LNA strings at n = 10, 11, 12 found no certified-inequivalent pair with lam < 1.5 (lowest 1.661 at n = 12): the patched search says NO there (slack 0.5 and 30), a within-quipu control says YES; NO at lam < 1.5 is untested because no such pair exists at n <= 12. Open: two-Salem pairs N(12,5)~N(12,4), N(12,7)~N(12,6); mixed-digit controls.

## E-273 — Literature, T5 / H-023: Oppermann 1504.02617v1 has no "Lemma A" and requires only "no loop of degree 0 at i"; the cancellation step is Prop. 7.6; Anick's criterion numbers are secondary (via Gartner)
*2026-10-31* · **no run; sources: arXiv 1504.02617v1 LaTeX, Gartner 1212.2118 l. 819-857 (re-fetched by the referee)** · *workshop round 101, theorist, refereed by toolsmith (minor revision, answered)*

Scope: Oppermann v1 only (journal version unseen). Anick, J. Algebra 78 (1982) Thm 3.1 (monomial sequence strongly free iff combinatorially free), Th. 3.2 (leading-term criterion, lex orders) and Forré Th. 2.6 (arbitrary multiplicative orders) are cited from Gartner, primaries unseen. The repo code does not exercise loops of degree >= 1 at i, so a code check is vacuous. The 6 968 / 10 206 figure is E-235's own control.

Result: (1) the source has no Lemma A and cites neither Anick nor Halperin-Lemaire; cancellation is Prop. 7.6 with a two-sentence proof, so Lemma A is the workshop's own bridge. (2) Theorem 1.1, Def. 3.2 (Step 4) and Thm 7.5 hypothesise only "no loop of degree 0 at i": loops of degree >= 1 at i and cyclic D(i) are inside the theorem; E-235's "no loop at i of any degree" is stronger than the source needs. (3) For a loop phi of degree >= 1 the differential of phi*alpha^-1 carries an extra term beta^*(beta phi alpha^-1), so the cancellation is unitriangular, not diagonal; this is the step that case needs. Consequence for H-023: the "loops" joint is a gap of our proof of Lemma A, not of the source; E-211's library refusal for cyclic D(i) is stricter than Oppermann.

## E-272 — Literature, T3/T8 / H-024: "derived equivalent => Z-congruent Cartan matrices" is published (Ladkani); the Phi-equivariance is carried by the same P in Lemma 3.14's proof; Nikulin "class = genus" is Corollary 1.13.3, secondary source only
*2026-10-31* · **no run; sources: arXiv math/0610685, math/0702060, 1404.5460 (LaTeX), 7 e-prints in all** · *workshop round 101, scholar, refereed by skeptic (minor revision, answered)*

Scope: literature only. Nikulin 1979 itself not read; Happel's book, Barot-de la Pena, Bayer-Fluckiger, SPLAG ch. 15 not reached.

Result: (1) Ladkani math/0610685 Cor. 3.13 (posets; stated for the Euler matrix 1_X^-1, so the Cartan form is P <-> P^-T) and math/0702060, Concluding remarks, "Grothendieck groups" (arbitrary finite-dimensional algebras, unnumbered sentence: P^t C_L P = C~_L). (2) The proof of math/0610685 Lemma 3.14 (l. 738-748) writes M2 M2^-t = P M1 M1^-t P^-1 with the same P as the congruence, so P Phi_A = Phi_B P is visible in the proof though not stated; with Cor. 3.15 (conjugacy only). (3) Nikulin's "class = genus" for indefinite even lattices is cited as Cor. 1.13.3 (not Proposition) by 1404.5460 l. 336; label stays UNVERIFIED at source; no E-265/E-269 NO uses it.

## E-271 — T7 / H-010, new pair shape (8:4)(10:4), k = 3, margin 2 (+ four k = 4 controls): 9 of 9 two-bystander cells stay at overlap 2 (7 to 20 LNAs each), but 0 of 4 informative single-bystander controls lowers it, so the cells are consistent with H-010 and could not have failed
*2026-10-30* · **`timeout 10m .venv/bin/python workshop/rounds/099/experimentalist_pairs.py 3 2 "8,4:10,4" "7,2:13,2;14,2:15,2;7,2:15,2;6,2:14,2;6,2:15,2;7,3:14,2;12,3:5,2;12,3:15,2" --jobs 4` (3 m 56 s; further commands in `workshop/rounds/099/experimentalist.md`)** · *workshop round 099, experimentalist, refereed by scholar (minor revision, answered; stepped-chain control not done)*

Scope: ONE pair shape (8:4)(10:4) (base overlap 2), k = 3, margin 2: 6 m = 2 cells plus 3 cells with an m = 3 bystander sharing 2 arrows; controls: 6 single-bystander cells at k = 3 and 4 at k = 4, of which only 4 are informative ((7,3), (12,3) at k = 3 and k = 4; the rest reach 0 LNAs, do not embed, or have base overlap 3). A start at 9 gives base 3 or does not embed (3 cells, 30 s). Capped sample, no proof.

Result: no cell reaches an LNA with overlap below 2, but the E-230 / E-241 contrast (bystanders alone stay at 2, a run of three goes to 0) cannot be reproduced for this pair: no tested control lowers it. The stepped chain (starts 8, 10, 12) is untested. H-010 is not contradicted and not supported by this shape; E-029 and the isolated-pair restriction of H-010 (HYPOTHESES.md l. 1023) are the prior record.

## E-270 — T3/T8, n = 10, one key group (323 rows): q_S of C + C^T has no power beyond signature on the Phi^18 group; 90000000 and 00000030 (equivalent, E-190) have isomorphic q_S, a MISS for the refutation test
*2026-10-30* · **`timeout 10m .venv/bin/python workshop/rounds/099/skeptic_qs_periodic.py` (16 s); independent brute-force check `workshop/rounds/099/skeptic_qs_check.py` (< 1 s)** · *workshop round 099, skeptic, refereed by theorist (minor revision, answered)*

Scope: n = 10, the single Phi^18 key group; exact Cartan arithmetic; the 321 / 2 partition is a det and signature partition (both det 4; signature (10,0) vs (8,2)), with `disc_iso` called only inside the signature-equal class. Says nothing about n >= 11 or the 140 group.

Result: pre-registered refutation test (q_S non-isomorphic for an equivalent pair) is a MISS: q_S(90000000) ~ q_S(00000030), explicit isometry; the discriminant group has order 4, so the form is fixed by signature mod 8 (Milgram) and the test has almost no power. The group splits into 321 rows (D_10, E-190) and 2 rows (34504030, 50505000, equivalent by E-178's 7-step move), the same split signature gives. Recorded joins for the 321: E-178 has 320 rows in one orbit under the moves; 90000000 is identified with D_10 by E-190 and is not joined by moves (E-190, E-224). E-265's invariant survives, untested at n = 10 in any real sense; the agenda item stands for n >= 11.

## E-269 — T3/T8, n = 12, key group of 140 (36 + 40 members, two quipus): the certified-inequivalent pair is NOT Z-congruent as Cartan matrices (9 of 9 cross pairs; 6 of 6 within-quipu pairs are), by an exhaustive search of the rank-14 Phi-commutant lattice
*2026-10-30* · **`timeout 10m .venv/bin/python workshop/rounds/099/maverick_iso140.py 30` (5 s); `... maverick_iso140.py table 3` (85 s); `maverick_ctl.py`, `maverick_transp.py`, `maverick_setup.py` (each about 5 s)** · *workshop round 099, maverick, refereed by skeptic (accept)*

Scope: n = 12, the key group of 140 only: the open pair of E-265 plus up to 3 members per quipu (15 pairs; the 9 cross pairs run at slack 0.5 only). Search bound is a floating-point majorant, not interval arithmetic; the referee re-derived it independently, checked the identity numerically on R = Phi^k, and ran slack 60 (23 818 lattice vectors, 0 isometries; slack 100 overflows the 300 000-vector cap). Not claimed: that S_a, S_b are non-isometric (same genus).

Reduction: C = S(1 - Phi^-1)^-1 with S = C + C^T, Phi = -C^-T C, so P C_a P^T = C_b iff R = P^T lies in the commutant {R Phi_b = Phi_a R} (rank 14) and R^T S_a R = S_b. S has signature (11,1), the hyperbolic plane is the Salem eigenplane of the degree-8 factor, so the isometries commuting with Phi are a finite set times Phi^Z; `qfminim` lists every commutant vector up to the bound 13.11 (slack 30: 42.6) and each is tested in exact integers. Controls: P = I, a random elementary Q (found), the 6 within-quipu pairs (found, 2 or 4 solutions each). The transposed test C_a vs C_b^T is also NO, but it is the same question here since C_a ~ C_a^T (redundant, not independent). Controls pass only with about 1.1 of room at the default bound (identity has norm 12), supplied by the slack 30 / 60 runs.

Consequence: E-259's list of Cartan-indistinguishable certified pairs is empty at n = 11, 12 (q_S: 7 of 8, this: the eighth). Finiteness is specific to signature (n - 1, 1) with one Salem pair.

## E-268 — T10, n = 9, one pair: the 8 key-kept J != 0 edges (E-254, E-244, E-239), taken as undirected moves with radius-1 balls of their children, give no meet of 2400230 (F/R depth 8) and 3304000 (depth 6); the test is nearly vacuous and says nothing about the J = 0 premise
*2026-10-29* · **`timeout 10m .venv/bin/python workshop/rounds/098/toolsmith_j98.py` (stages in the script's docstring; output `workshop/rounds/098/toolsmith_j98_out.txt`)** · *workshop round 098, toolsmith, refereed by experimentalist (minor revision, answered)*

Scope: only these 8 edges as undirected moves (assumption, not derived), F/R balls A8 (20 210 nodes, rebuilt) and B6 (15 401), plus radius-1 balls of the 8 children (+14 on the A side, +94 on the B side); n = 9. The A depth < 8 and B depth-6 scans are E-254's and E-244's, not rerun (the 6 kept parents and the depth-5 scan of 2 958 parents were replayed).
Result: 0 Weisfeiler-Lehman bucket pairs, 0 isomorphism tests, no meet. All 8 children are non-LNA, so the lnaMoves layer adds nothing. Control: 4 of 7 B children are iso to a node of the plain depth-6 B ball at depth 6, the other 3 lie beyond it (E-244 joined them at 7-8). The result follows from E-254/E-255 plus component membership: only the A child's 14 nodes could have produced a hit. A meet would have meant a missing J != 0 move; a no-meet leaves the J = 0 premise untouched. No overnight run proposed (the only extension, 2400230 at depth 9-10, is hours at about 1 kept step per 20 000 parents).
Consequence: the E-238 / E-255 move-set gap is not closed by the recorded J != 0 edges. T10's next item is a certificate for a non-LNA pair that is not a move set, or closure for the ledger.

---

## E-267 — T3/T8: Nikulin Prop. 1.13.3 ("class = genus") not found in 28 arXiv e-prints (E-265's citation stays UNVERIFIED); Thm 1.14.2 and Cor. 1.13.4 are what other authors cite for "unique in its genus", and its hypotheses hold for the n = 12 key group of 140; the shift slope b/a is constant on the 26 logged members of 4 FCY-type groups (re-read of E-253)
*2026-10-29* · **`.venv/bin/python workshop/rounds/098/scholar_slope.py` (parity and order checks print PASS/FAIL)** · *workshop round 098, scholar, refereed by maverick (minor revision, answered)*

Scope: arXiv e-prints only (Nikulin's 1979 paper is not on arXiv; "not found" means not found in these 28, listed in `workshop/rounds/098/scholar.md`); none quotes the text of 1.13.3, 1.13.2 or 1.14.2, only cites them (e.g. 2202.08030 l. 863: Cor. 1.13.4 for uniqueness of an even lattice of signature (2,10); 1902.00229 Lemma and 2103.07324 l. 353: Thm 1.14.2, with a rank-versus-length condition). For the 140 pair `workshop/rounds/097/maverick_pair140.out` gives det S = -40, rank 12, diag S = 2 > 0, so S is indefinite and the cited hypotheses hold, with the theorem's own wording unread. Slope: round-091 logs only (26 members; 535 at n = 11, 1185/2300/3992 at n = 12), a statement about nu^a P_l on logged members; the 4 non-FCY groups are untested; (-1)^(a+b) and a = order match the logged field in 4 of 4 groups.
Result: E-265's "class = genus (Nikulin 1.13.3)" is not upgraded; do not cite 1.14.2 in E-265 until its statement is quoted from a source. The slope is already in E-253 / E-261 (rediscovery, nothing new).

---

## E-266 — T4 / H-020 H1, correction to E-262, widths 3..11, lengths w+1..w+3: for 298 of the 304 class-B rules the first mutation leaves the LNA class, for 6 (widths 6 and 7) it leaves at step 2; at width 5, lengths 6..8, the first-step split is r_v = 2 (A, 80 of 80 matches) versus r_v >= 3 (B, 112 of 112)
*2026-10-29* · **`.venv/bin/python workshop/rounds/098/theorist_b5.py`, `theorist_b5_classify.py`, `theorist_b_all.py`, `theorist_exceptions.py` (the last 2 to 10 min)** · *workshop round 098, theorist, refereed by skeptic (minor revision, answered)*

Scope: width-5 detail at lengths 6..8 (24 floating rules, 14 B, 10 A, every match); first-step table over 414 rules at lengths w+1..w+2 (408 of 414); the 6 exceptions and the 298 / 6 split re-run at w+1..w+3 (E-262's range). Criterion fixed beforehand: E-187/E-205's verdict on the first mutation equals the engine's at every match. Class B is defined by a step leaving the LNA class, so the result is largely definitional; the content is the exceptions and the r_v reason.
Result: HIT on width 5 (112 of 112 B matches: gated, not an LNA, r_v = 3 for 13 rules and 4 for the rule (0,3),(1,4) -> (0,4),(2,3); r_v constant per rule). The 6 exceptions (width 6: 2, width 7: 4; 48 matches) have an LNA first step at r_v = 2 and leave at step 2 at a vertex with r_v = 3: no new exception at w+3, no mixed rule. None of the 14 B rules replays, and E-187 says nothing after the first step. The r_v characterisation beyond width 5 and the middle algebras' Gabriel quivers are not done.
Consequence: E-262's headline "for the 304 class-B rules the first mutation leaves the LNA class" is true for 298 and false for 6 (corrected in place in E-262). H1's status is unchanged.

---

## E-265 — (eighth pair decided by E-269) T3/T8, n = 11, 12: the discriminant quadratic form q_S of S = C + C^T separates 7 of the 8 profile- and probe-equal certified-inequivalent pairs of E-259 (all 3 at n = 11, 4 of 5 at n = 12), so those pairs are not Z-congruent as Cartan matrices; the eighth (n = 12, key group of 140) has the same genus and its C-congruence is undecided
*2026-10-29* · **`timeout 10m .venv/bin/python workshop/rounds/097/maverick_cartanZ.py 11 3` and `... 12 3`, `maverick_genusscan.py N` (N = 9..12), `maverick_control.py`, `maverick_pair140.py`, `maverick_pieces.py`** · *workshop round 097, maverick, refereed by skeptic (minor revision, answered)*

Scope: n = 11 (3 pairs, plus the key group of 50, outside E-259's eight) and n = 12 (5 pairs), up to 3 members per quipu, every cross pair compared; whole-key-table scan n = 9..12 for |det S| <= 4000. The NO is for Z-congruence of the Cartan matrices (q_S is invariant under S -> P^T S P); it is a NO for derived equivalence only for finite global dimension (Happel/Rickard), not shown for these LNAs, and those pairs are already quipu-certified inequivalent. For the 140 pair only "same genus" is shown: Z-congruence of S would follow from class = genus (Nikulin 1.13.3, cited from memory, UNVERIFIED); C-congruence (which also needs P Phi_a = Phi_b P) is decided for no pair.
Result: q_S differs for 7 of 8 pairs (n = 11 sizes 242, 282, 36; n = 12 sizes 372, 754, 54, 54-det-60 groups: 9/9 cross pairs each; also the group of 50 at n = 11, 9/9). All 36 within-quipu pairs have isomorphic q_S. This is the first Cartan-level NO with power: the earlier probes (det, signature, SNF(xC + C^T), F-047 profile) were equal. The 140 group (|det S| = 40): q_S isomorphic for all 9 cross pairs, the four Phi-pieces ker f(Phi) have equal rank, signature, determinant and discriminant form, local tests mod 2, 3, 5, 7 agree. q_S also splits key groups beyond the quipu pairs: n = 9: 1 of 19 (the F-010 pair, calibration), n = 10: 3 of 40, n = 11: 4 of 79 (the four groups with >= 2 quipus), n = 12: 15 of 176 (12 of the 13 groups with >= 2 quipus). Controls: q_S invariant under a random unimodular congruence and a vertex swap; constant on verified-move orbits (0 of 513 orbits at n = 12 split), but that control evaluates only a small subset of each orbit set (132, 185, 319, 645 members at n = 9..12).
Consequence: a Cartan-level YES (E-232, E-242) can no longer be claimed for a pair in the 7 separated groups; the E-259 list of Cartan-indistinguishable certified pairs shrinks to one (n = 12, 140). Open: Z[Phi]-module isomorphism and isometry for that pair (a number-field computation, not run); verification of Nikulin 1.13.3.

---

## E-264 — T10 / T5, n = 4..6: in a random sample of acyclic monomial/commutativity parents, every step the search takes satisfies E-235's hypothesis and has dim End(T) = dim of the repo child; the E-248 pattern (degree-1 relation arrow parallel to an arrow out of i) is never taken because `isIllegalRelation` discards it before `reduce`; its degree-2 analogue (Anick chain a b c plus a parallel arrow) is taken and checks out
*2026-10-29* · **`timeout 10m .venv/bin/python -W ignore workshop/rounds/097/skeptic_omega.py 4 6 150 3`, `skeptic_omega_census.py 4 6 300 97` and `... 5 6 300 97 pat2`, `skeptic_rootcount.py`** · *workshop round 097, skeptic, refereed by theorist (minor revision, answered)*

Scope: sample only (450 search roots; 855 and 514 census roots), n = 4..6, search depth 3; random acyclic parents with a planted relation omega: i ~> t parallel to an arrow i -> t, and a planted Anick chain plus arrow; dimension data only (no multiplication); F steps only; among taken steps only J = 0 ones (the gate refuses the J != 0 ones). For the 271 cyclic-child steps "dim End(T)" is a truncated path count up to arrow length 12 (stable between caps 10 and 12), a heuristic.
Result: 5 136 steps taken by `mutationSearchDepthFirst` plus 2 119 census steps, 0 mismatches; every taken parent acyclic, so no loop at i (E-249 for the n = 7 parents, here for the sample). 1 519 PAT pairs (relation parallel to an arrow out of v), 0 taken. DEG2PAT: 9 and 229 taken, all with cyclic child and truncated dims = End(T). Stated beforehand: a miss tests only link L1 (the rewrite is End(T)) and says nothing about L2 (T tilting, J = 0), so it does not raise the premise's credibility beyond "the rewrite is End(T)".
Consequence: E-248's counterexample cannot arise in the search as coded (code property, not a proof); the discard also loses those edges (the skeptic's Next). H-015 unchanged.

---

## E-263 — S-1 / E-146, n = 15, key level only: in the full key scan (2 674 440 rows) the lone-3 key class at (5,6)/(6,5) (18 328 rows) has free-end deletion images in 2 n = 14 keys for K >= 3, 4 and 5 and in 1 key for K = 6 (no K >= 7 end exists), confirming K0 = 5 on the whole class; the (4,7)/(7,4) class (21 045 rows) is messier (12 image keys at K >= 5)
*2026-10-29* · **`.venv/bin/python workshop/rounds/097/experimentalist_scan15.py --plan`; `workshop/rounds/097/experimentalist_scan15_batch.sh` x 5 (9 min each, resumable, 96 shards, about 46 min on 4 workers); `experimentalist_scan15.py ends`; `experimentalist_scan15_split.py`** · *workshop round 097, experimentalist, refereed by theorist (minor revision, answered)*

**Correction (round 114, E-301, R-015):** the clause "the (4,7)/(7,4) class is messier (12 image keys at K >= 5)" is wrong: it comes from a digit-join writer bug in `experimentalist_scan15.py`; the clean count gives K0 = 4 (2 keys at K = 3, 4; 1 key at K >= 5). The (5,6) result is unaffected.

Scope: n = 15 only; Coxeter key (`lnaCoxeterKey`) only, not derived class or move orbit; images by `removeVertex` of the head or tail vertex of a row with end stretch K >= 3 (K = free vertices before the first / after the last relation); n = 14 class level and move orbits not computed; S-1 item 1 (n = 10 -> 9) not attempted. The full 46-minute scan was not re-run by the referee (shard 17 of 96, `ends` and `split` re-run byte-identical). Shard files lack trailing newlines: concatenate with a separator or use `ends`.
Result, class (5,6) (n = 14 image key 0 / 1): K = 3: 972 / 824; K = 4: 444 / 272; K = 5: 142 / 130; K = 6: 66 / 0. So "K >= 5 transports" fails (two keys) and "K >= 6 transports" holds, the E-146 prediction K0 = 5 on the full class instead of one witness (E-173). The (4,7)/(7,4) class is not clean, so the free-end law is not a statement about every key class; one K = 3 end returned None. The author's remark that the K = 5 split is not carried by the lone 3 is NOT promoted: the referee counts 4 rows with both ends K >= 5 (264 of 272), the author's recount did not reproduce it. Mostly already recorded in E-146, E-173, E-135; new: the full class scan, class sizes, the K table and the cheaper two-pass plan (key scan first, then images of ~40 000 members, 16 s).

---

## E-262 — T4 / H-020 H1, all 414 floating rules of `lnaMoves.VERIFIED_MOVES` (widths 3..11): for the 110 class-A rules every step lands in an LNA and a replay with the E-187/E-205 one-step rules alone reproduces the predicted row (0 disagreements at lengths w+1..w+3, widths 6, 7, 9, 10 also at w+4); for the 304 class-B rules the first mutation leaves the LNA class and E-187 does not apply (argument incomplete: label-swap rule empirical n <= 8, locality extension a sketch, width 11 at w+4 not run)
*2026-10-28* · **`.venv/bin/python workshop/rounds/095/theorist_rowmodel.py` and `workshop/rounds/095/theorist_w4.py WIDTH` (commands and outputs in `workshop/rounds/095/theorist.md`)** · *workshop round 095, theorist, refereed by skeptic (minor revision, answered)*

Scope: all 414 floating rules, widths 3..11. Row model checked against the repo engine on 9 396 cases (n = 4..8, every v, both directions, 0 violations). Class A (A/B counts by width: w=3: 2 A, 4: 4, 5: 10, 6: 30, 7: 32, 8: 20, 9: 6, 10: 4, 11: 2). Replay lengths: w+1..w+3 all widths; w+4 for widths 6, 7, 9, 10 (A/B split unchanged, no mixed rule; width 9: 84 matches, width 10: 56, all agree); up to 13, 11, 11, 12 for widths <= 5, 6, 7, 8. Width 11 at w+4 not finished in 10 minutes (next round, per rule).
Correction (round 098, E-266): the title's "for the 304 class-B rules the first mutation leaves the LNA class" holds for 298; for 6 (widths 6, 7) the first step is an LNA and the class is left at step 2.
Result: a split of H-020's H1 by proof coverage, not by truth: class A is supported by the replay, which needs the vertex-label swap rule (a right mutation at position p swaps labels p, p+1; left p-1, p), read off the engine (1 049 results, n <= 8), not proved; the extension to all lengths rests on a locality sketch whose third step is unproved. Class B needs a one-step rule for Nakayama-like algebras with a vertex of out-degree 2 or one extra arrow. H1's status is unchanged (no change to any H-020 line).

---

## E-261 — T6 / T3/T8, literature: no source found defining H-017's "relations minus cords" or an Euler signature defect (negative, search-bounded to 5 e-prints and ~25 arXiv queries); Tits form = Euler form as matrices iff gl.dim <= 2 (derivation, Bongartz step UNVERIFIED); citations of E-251, E-253, E-257 match their sources except the rank-1 step of twisted FCY; Serre-dimension slope |b|/a re-reads E-253's shifts and adds no test
*2026-10-28* · **`workshop/rounds/095/scholar.md` (Reproduction; no script, nothing computed)** · *workshop round 095, scholar, refereed by maverick (minor revision, answered)*

Scope: 2012.11927, 1107.3299, 1310.1557, 2512.19873, 2606.15595 read as LaTeX at the cited labels only (none committed); about 25 arXiv API title/abstract queries (thin index, 0-5 hits each); MathSciNet and journals not searched; Bongartz 1983 and Brustle Thm 1.2 not read in source.
Result: (1) "Not found" for the H-017 quantity; not claimed: that none exists, nor that relations minus cords is not a function of the Euler form. (2) Tits form q_A (arrows, minimal relations) and the Euler form (all Ext^k) agree as matrices iff Ext^{>=3} vanishes, i.e. gl.dim <= 2 (scholar's derivation; the referee checked it by hand on A_4, rad^2 = 0); the all-ones sum of the Euler matrix is not derived-canonical. (3) The twisted-FCY rank-1 step behind E-251(2) was not matched at its definition (Herschend-Iyama). (4) For the n = 11 535-group the shift slope |b|/a is 16/15 on 8 of 8 sampled members (`workshop/rounds/093/maverick_shift11_g3.out`), with Phi^a = (-1)^(a+b) I so b is even; the b/a comparison across key-equal groups is already E-253's (26 of 26 one shift per key); the sign of b against the standard FCY convention is unchecked.

---

## E-260 — T7 / H-010, pair (8:3)(9:3), k = 5, margin 1 only (not margin 2): in 5 of 5 sampled m = 2 two-bystander cells no LNA with overlap below 2 is reached inside the margin-1 window; 2 of 2 completed run-of-three controls reach 0 (21 of 37 and 25 of 46 reached LNAs); H-010 not contradicted (capped to one pair shape)
*2026-10-28* · **`timeout 10m .venv/bin/python workshop/rounds/094/experimentalist_k5par.py 5 1 "11,2:12,2" --jobs 4`** (156 s; the other cells 2-10 min each, commands in `workshop/rounds/094/experimentalist.md`) · *workshop round 094, experimentalist, refereed by theorist (minor revision, answered)*

Scope: pair (8:3)(9:3) only; k = 5; margin 1; 5 of the 18 E-230 m = 2 cells ((11,2)(12,2), (6,2)(7,2), (7,2)(11,2), (6,2)(11,2), (7,2)(12,2)) and controls (7,3)(12,2), (10,3)(5,2). Full enumeration inside the window. `experimentalist_k5par.py` is a first-move-split reimplementation of `localMutationSequences`, checked against the serial library walk at k = 3, 4 (margin 2) and k = 5 margin 1 for (11,2)(12,2) only (31 = 31); the other six cells rest on it. In only 2 of the 5 cells do the bystanders alone form a run of three. Margin 1 loses 2 of 23 LNAs at k = 4 in (11,2)(12,2) (21 vs E-241's 23, none lower). Margin 2 at k = 5 (790-2400 s per cell estimated), (6,4)(12,2) (timeout) and (10,4)(5,2) did not complete: a cost verdict, not a result.
Result: reached LNAs 31, 31, 38, 57, 57 for the five cells, min overlap 2 each; controls reach 0. Extends E-241 along k.
Open: margin 2 at k = 5 (about 1 h wall on 4 cores, an `OVERNIGHT.md` proposal, not approved); a faster `localMutationSequences` for k = 6; a proof that lowering needs a run of three.

---

## E-259 — T3/T8, n = 10, 11, 12: no periodic key group holds two quipu-named LNAs (0 of 22), so the record certifies one inequivalent pair in a periodic group (the n = 10 pair of E-178 / E-190) and no pair known to be Cartan-congruent; the certified-inequivalent pairs that remain are in non-periodic key groups, 8 of them profile- and SNF-probe-equal (3 at n = 11, which is E-117's list with quipu certification added; 5 at n = 12, new)
*2026-10-28* · **`timeout 10m .venv/bin/python workshop/rounds/094/maverick_quipupairs.py N` (N = 10, 11; 12 about 2.5 min), `maverick_quipuprofile.py N` (N = 9..12), `maverick_quipucartan.py N` (N = 9..12)** · *workshop round 094, maverick, refereed by skeptic (minor revision, answered)*

Scope: only LNAs with almost separate relations get a quipu name (Ladkani / 2305.06642 `quipuForAlmostSeparateLNA`); "periodic" = some member has Phi^a = +-I with a <= 200, definite groups included; profile tests use up to 3 members per quipu, probes 2; Cartan congruence is decided for no pair; n = 9 calibration is one pair.
Result: key groups with >= 2 quipus: n = 9: 1, n = 10: 2, n = 11: 4, n = 12: 13 (matches the F-010 table); periodic groups with >= 2 quipus: 0 of 5, 7, 10. F-047 profile separates n = 10 2 of 2, n = 11 1 of 4, n = 12 8 of 13 groups. Profile-congruent certified pairs (the test for any non-Cartan invariant): n = 11 key sizes 242, 282, 36 (det 1, signature (10,1), SNF(xC+C^T) x = -5..5 equal), n = 12 key sizes 372, 754, 54, 140, 54 (det 1, signature (11,1), probes equal). The probes are weaker than the profile (n = 9 F-010 pair). The explanation that a tree algebra with periodic Phi is Dynkin is not proved or cited; the count does not use it.
Open: decide Z-congruence of C for one such pair (E-232 machinery needs periodic Phi); pairs with overlapping relations are unnamed.

---

## E-258 — T5, F/R side convention for acyclic MONOMIAL parents with zero relations of arrow length 3-4 (n = 5, 6, 7; 458 parents; seeds 0..2999 / 0..2999 / 0..1499): repo F child = End(T_R)^op and R child = End(T_L)^op on labelled Cartan and arrow data, the other side never; gate = tilting of the matching side in every pair (about 16 400 per side), including 1 027 F / 1 049 R gate-open and 507 / 498 gate-closed steps at vertices on a long relation (capped sample; dimension data only)
*2026-10-28* · **`for a in "5 3000" "6 3000" "7 1500"; do set -- $a; timeout 10m .venv/bin/python -W ignore workshop/rounds/091/skeptic_convention2.py sweep $1 $2; done`; per-vertex counts: `workshop/rounds/094/skeptic_conv2_local.py` (outputs `skeptic_conv2_local_n{5,6,7}.out`)** · *workshop round 094, skeptic, refereed by theorist (minor revision, answered)*

Scope: acyclic monomial parents, simple arrows a -> b with a < b, minimal zero relations of arrow length >= 2; relations of arrow length 3: 417 parents, 4: 40, 5: one parent (n = 7, an anecdote). Match is on the labelled Cartan matrix and Gabriel arrow counts only, not multiplication. A vertex is "on" a long relation if it lies on its vertex sequence, obstructing or not. Non-monomial, parallel-arrow and cyclic parents are not covered; E-080 is the known non-monomial place where gate and tilting differ.
Result: extends E-252 from length-2 relations to arrow length 3-4: 0 mismatches, 0 crashes, the other side differs in every tilting step. Gate-open/closed at vertices on a long relation: F 1 027/507, R 1 049/498; at adjacent vertices F 457/98, R 438/91. The R gate, unrun in E-252, agrees with T_L tilting. The first count of 1 522 F / 1 529 R steps was per parent, not per step (referee). Fosse's side is quoted in E-257; "repo F = Fosse right" remains the dimension-level reading.
Open: multiplication in the child (relations, not dimensions); non-monomial, parallel-arrow, cyclic parents; arrow length >= 5.

---

## E-257 — T5/T3/T8, literature: Fosse's 2112.08129v2 convention sentences quoted (right = cocone of a minimal right approximation of P_i, paths right to left, End^op; no mu^+ / mu^-); none found among the title/abstract matches of 27 arXiv queries: a derived invariant of Nakayama algebras beyond the Cartan data that separates key-equal periodic groups (negative, search-bounded)
*2026-10-28* · **`workshop/rounds/093/scholar.md` (Reproduction; no script; v2 e-print committed as `research/literature/sources/2112.08129v2-fosse-combinatorial-tilting-mutation.tex`)** · *workshop round 093, scholar, refereed by maverick (minor revision, answered)*

Scope: Part 1 the v2 e-print (sha256 of the `.src` d5b2f668...6c6d, equal to E-208's; of the committed `.tex` d4dce41e23c5...fffaf17). Part 2: 27 arXiv API title/abstract queries (2026-10-28), 2606.15595v1 and 2607.10913v1 read in source; MathSciNet, full-text search not available.
Result: (1) Fosse's own sentences fix "right" mutation (l. 84, 91-94, 375, 137-138); the identification "repo F = Fosse right" of E-252 remains the project's dimension-level reading, not a statement of the paper. (2) The nearest candidate for a separator of same-key groups is the integral Cartan lattice (Z-congruence of C, GL_n(Z)-conjugacy of Phi), which is Cartan-level, posed as open in 2606.15595 `q:lattice`, and tested by E-209 / E-232 (no separation, n = 11 15-group). The enriched Hochschild calculus of 2606.15595 gives for an LNA only the class of Phi over k (the scholar's inference, UNVERIFIED; for periodic Phi that is the Coxeter polynomial, already in the key). Most of Part 2 repeats E-251; Avella-Alaminos-Geiss is closed by R-008. Not claimed: that no such invariant exists.

---

## E-256 — T5/T10, (a) CONDITIONAL on the omega-reduction of E-235: d_1 of Oppermann's Def. 3.2 has the shape of Lemma A of E-240 on 600 random graded parents with no loop at i (6 347 letters, 572 theta terms, signs exact); (b) Hom(T,T[-1]) at S = -1 is J != 0 restated (E-128), one new row (E-254)
*2026-10-28* · **`.venv/bin/python workshop/rounds/093/theorist_step4.py`, `theorist_graded.py 600`, `theorist_homtable.py` (outputs `*_out.txt`)** · *workshop round 093, theorist, refereed by toolsmith (minor revision, answered)*

Scope: (a) star == 1 part d_1 only, arrow degrees 0..2, no loop at i; not gr_G of the full D (the 2 354 star-0 terms of the parent's d are removed only by the omega-reduction); the omega-reduction and "d lowers ||.|| by 1" are granted from printed degrees, not proved; loops at i and d^2 = 0 open. (b) n = 9, three replayed paths (E-233, E-239, E-254), 17 J = 0 steps (path prefixes, not a control) and 3 J != 0 steps; E-234 and E-244 not replayed.
Result: (a) d_1(theta_{phi,alpha}) = (-1)^deg(phi) phi alpha^* on 572 of 572 thetas (132 with deg(phi) = 1), theta set = U_i x A, X1 and Y disjoint: 0 failures in H1-H4. So E-235 step 4 lands in the hypotheses of Lemma A of E-240, conditional on the omega-reduction. (b) At S = -1 Hom[-1] total = sum J_i (3, 2, 2 at E-233, E-239, E-254) and Hom[1] = 0, both zero at the 17 J = 0 steps; this is E-128 / E-161, so a detector of J != 0 by construction and no NO for the J = 0 premise; the only new datum is E-254's row (2 / 0 at S = -1, 1 / 1 at S = 0).

---

## E-255 — T10, n = 9, 2400230 (radius 8) vs 3304000 (radius 6): no meet with one `lnaMoves` jump layer (jumps from LNA nodes only) on top of J = 0 F/R moves; implied by the component census (0 common components) and E-238; E-244 index 8427's child is isomorphic to 8063's child (MISS, no information on the J = 0 premise)
*2026-10-28* · **commands in `workshop/rounds/093/toolsmith.md` (Reproduction): `workshop/rounds/093/toolsmith_unionjoin.py` on the `workshop/rounds/087/toolsmith_d6scan.py` balls (the depth-8 build needs a rerun after exit 2)** · *workshop round 093, toolsmith, refereed by skeptic (minor revision, answered)*

Scope: n = 9; balls of 20 210 (2400230, depth 8) and 15 401 (3304000, depth 6); one jump layer, over-approximated; J != 0 only through the 8427 child; iso meets up to relabelling (WL hash 3 iterations then networkx). Builds reproduce the recorded sizes; the referee reproduced counts, 0 common components, 0 WL pairs and the B-B control.
Result: 160 LNA nodes in the 2400230 ball (9 classes) and 68 in the 3304000 ball touch 3 + 3 `lnaMoves` components with none in common; 2400230 is an isolated `lnaMoves` vertex; the F/R meet A(8) against B(6) has 0 WL pairs (repeats E-226 / E-254 at larger radius); the child of E-244 index 8427 is isomorphic to the child of 8063, which E-244 joined at total 6, so it is no new bridge. A MISS here cannot be a NO: 2400230 ~ 3304000 is certified (E-238); it measures the move set.

---

## E-254 — T10, n = 9, 2400230 ball to depth 8 (20 210 nodes) scanned for key-kept `perI` J != 0 steps: one (parent depth 8), its child joins the 2400230 ball and has no meet with the 3304000 radius-5 ball; the 2400230 radius-6 ball has no meet with it either (5 + 6): the calibration does not close the move-set gap of E-238 (null, partial coverage)
*2026-10-27* · **commands in `workshop/rounds/091/experimentalist.md` (Reproduction): `workshop/rounds/091/experimentalist_jscan.py` on the depth-8 pickle of `workshop/rounds/087/toolsmith_d6scan.py build 2400230`, then `workshop/rounds/082/skeptic_join.py side|meet`; outputs `experimentalist_jscan_out.txt`, `experimentalist_jscan2_out.txt`, `experimentalist_meets_out.txt`** · *workshop round 091, experimentalist, refereed by toolsmith (minor revision, answered)*

Scope: n = 9; E-212 `moves` balls (gate, J = 0 `tiltingPlus`, key kept); 2400230 to depth 8, all 20 210 nodes scanned as parents; 3304000 only at radius 5 (4 046), its J != 0 steps are the recorded E-239 / E-244 ones, not rescanned; E-244 index 8427 not run here (run later in E-255: its child is isomorphic to 8063's, no new bridge; output `workshop/rounds/093/toolsmith_extra_out.txt` line 5); 2400230 depth 9-10 not built. The referee could not re-run (Bash unavailable) and checked logs, code and sizes only; the author re-ran the meets and the per-depth scan from the saved balls, not the builds.
Result: key(2400230) = key(3060000) = key(3304000) = `base`. 398 parents (655 steps) carry `perI`-flagged candidates, per depth 0,0,0,0,0,0,3,47,348 (none at depth <= 5); exactly one is key-kept (path F1 F1 F2 F3 R9 R7 R9 F3, step F at vertex 3), 1 in 20 210 parents, a single event, no rate. Its child C joins the 2400230 ball by a Hom-verified iso meet (total 9 = 3 + 6, positive control) and has no meet with the 3304000 radius-5 ball (C 4 + 5); 2400230(6) vs 3304000(5) has no meet. The recorded J != 0 children of E-234 belong to the other F-010 class and those of E-239 / E-244 lie in 3304000's own J = 0 component (7 = 1 + 6 steps), so they cannot bridge; only E-244 index 8427 and J != 0 exits of larger 2400230 balls could. Consequence: the gap of E-226 / E-238 is not shown to be closed by J != 0 steps, nor shown not to be; nothing about the J = 0 premise. Proposed (not approved): index 8427 against the 2400230 ball (3304000 depth-6 rebuild, 11 min); 2400230 depth 9-10 (about 55 000 / 150 000 nodes, resumable); 2400230(8) vs 3304000(6).

---

## E-253 — T3/T8, n = 10, 11, 12 periodic indefinite key groups: the rank-growth verdict for nu^k P_l (k <= 44-48) is constant on every group, 638 of 638 members at n = 11, 4 full groups and 4 samples at n = 12 (about 4 400 of 8 745), and 3 of 3 at n = 10; FCY-type on projectives (some R_a = n) in the 535 group (n = 11) and the 1185, 2300, 3992 groups (n = 12), no R_k = n for k <= K elsewhere; the verdict is no new splitter of key groups and no NO beyond the key
*2026-10-27* · **`.venv/bin/python workshop/rounds/091/maverick_groups.py`, `maverick_all.py`, `maverick_sweep.py`, `maverick_shift.py` (arguments and runtimes in the Reproduction section of `workshop/rounds/091/maverick.md`; logs `maverick_all12.out`, `maverick_shift11_g3.out`, `maverick_shift12_g{5,6,7}.out`)** · *workshop round 091, maverick, refereed by skeptic (minor revision, answered; one item partial)*

Scope: linear Nakayama algebras by Kupisch relation words, n = len + 2; "periodic" = Phi^a = +-I for a <= 200 with indefinite G; objects nu^k P_l only, k <= 48 (n = 11), k <= 44 (n = 10, 12), one prime GF(2^31-1); n = 12 groups of sizes 5, 66, 1185, 2300 run in full, the other four (302, 366, 529, 3992) evenly spaced samples of 66, 66, 66, 800 members; for the groups of Phi-order 72, 56, 45 the window K is below one period. "Non-FCY" means only "no k <= K with R_k = n". The shift form nu^a P_l = P_l[b] (sigma = id, b common to all l) was checked on 26 members only (8 at n = 11, 6 in each of three n = 12 groups); elsewhere only that nu^a P_l is a shifted indecomposable projective. The referee reproduced the n = 11 key-group table only; the growth runs were not re-run by him, and the fresh re-run in the response failed (Bash unavailable), so the evidence is the logs of the original runs (`maverick_all12.out` is their verbatim concatenation).
Result: every n = 11 group was already decided by E-245 / E-246, so nothing at n = 11 was left to run; the "n = 11" tag there for 34504030, 50505000, 45050400 is an n = 10 label (8-digit strings, n = len + 2; confirmed by the referee), E-246's scope line already says n = 10. FCY-type: n = 11 group of 535 (k = 15, shift -16); n = 12 groups 1185 (k = 20, -22), 2300 (k = 11, -12), 3992 (k = 21, -22). Non-FCY up to K: n = 10 both groups; n = 11 groups of 15, 24, 64; n = 12 groups of 5, 66, 302, 366, 529. No member disagrees with its group. R_k series and slopes differ between members of a group, so R_k is not an invariant and rank growth does not split key groups; the verdict is not a function of the Phi-order (orders 15 and 21 occur on both sides) nor of the sign of Phi^a. Consequence: T3/T8 item 2 (sweep all periodic groups at n = 11, 12) is done at this scope; erratum owed to E-245 / E-246 headings (n = 11 should read n = 10). Proposed for OVERNIGHT.md (not approved): n = 13 (key table about 40 min) and the full n = 12 groups (about 8 h).

---

## E-252 — T5, convention: on dimension and arrow-count data the repo's F = `mutateAtVertex` is Fosse's right and Oppermann's left mutation, R = `mutateLeftAtVertex` the other, labelled and with no op / transpose, in 2 307 tilting steps of random acyclic parents with length-2 zero relations (n = 4..7, arrows increasing in vertex label)
*2026-10-27* · **`.venv/bin/python -W ignore workshop/rounds/091/skeptic_convention.py sweep N SEEDS` (N = 4, 5, 6, 7; seeds 400/400/300/150; `demo` for the worked example; outputs `skeptic_convention*.out`)** · *workshop round 091, skeptic, refereed by theorist (minor revision, answered; re-runs not done, wording narrowed)*

Scope: acyclic parents, n = 4..7, simple arrows a -> b with a < b, zero relations of length 2 only; matching on dimension data (labelled Cartan matrix, Gabriel arrow counts), not on multiplication or relations; 1 713 F steps (1 464 acyclic children on Cartan and arrows, 249 cyclic children on arrows only) and 594 R steps (541 + 53); the independent K^b(proj) engine `skeptic_convention.py` is the author's own, and the "A^op" reading of Oppermann is the same engine on A^op, a reformulation and not a second test. Not covered: zero relations of length >= 3 (script `skeptic_convention2.py` written, not run), non-monomial parents, parallel arrows, cyclic parents, the R-gate, multiplication. The Fosse sentences are not quoted (his tex is not in `research/literature/sources/`); the naming of his side rests on the repo's paraphrase. Oppermann's side is read from 1504.02617v1: l. 214 (`\tail`), l. 900-901 (P_i* = Cone(P_i -> sum P_t(alpha))), l. 415, l. 577; his Hom convention is forced by the cone formula, not stated. The referee reproduced the 1 713 / 594 totals and the 388 gate-closed, 249 / 53 cyclic counts exactly from the committed outputs and by re-running `sweep`.
Result: in all 1 713 F and 594 R tilting steps the repo's child equals End(T_R)^op (F) or End(T_L)^op (R) on dimension data, and the other side and the transposed reading matched in none (power: M_R and M_L differ in every step). "Repo gate open" and "T_R tilting" coincide in all 2 101 (parent, vertex) pairs for F (1 713 open, 388 closed); not tested for R. Naming table, a reading: F = Fosse right = Oppermann left, R = Fosse left = Oppermann right; "left" is relative to a module side, not a property of the quiver rule. This closes E-220's "matched by one example only" caveat for acyclic parents with length-2 zero relations at dimension level only.

---

## E-251 — T3/T8, literature: no arXiv source found stating that a finite-global-dimension algebra (Nakayama, gentle, or other) can have periodic Coxeter transformation without being (twisted) fractionally Calabi-Yau; the merely cyclotomic case is classical (affine path algebras; all gentle algebras, 2407.04817v3 Thm C); 21 arXiv title/abstract queries, 2 papers read in source
*2026-10-27* · **no run; queries and counts in `workshop/rounds/090/scholar.md`** · *workshop round 090, scholar, refereed by maverick (minor revision, answered)*

Scope: arXiv API, 21 queries on 2026-10-27, max_results 10; read in LaTeX on the question: 2512.19873v1 (Pfeifer, Serre cyclotomic algebras) and 2012.11927 (Chan-Darpo-Iyama-Marczinzik, API v4); grepped only: 2606.15595v1, 2201.04446, 2407.04817v3, 0908.3510; abstracts only: 2502.14852v1, 1310.1910v1. Theorem labels and line numbers of the tex sources, not printed numbers. Not searched: Google Scholar, MathSciNet. A negative result: absence from these sources is not a proof that the situation is unknown.
Result: (1) 2512.19873v1: fractionally CY is exactly order 1 of "Serre cyclotomic"; order l gives (Phi^{2n} - 1)^l = 0 and polynomial entropy at most l - 1; the graded-gentle classification allows only types A and A~. The linear rank growth of E-245/E-246 is consistent with order 2, but R_k is not the paper's entropy and no test of Serre cyclotomy was made (idea only). (2) 2012.11927: for A/rad A separable, T(A) is periodic iff A has finite global dimension and is FCY; the twisted version holds with twisted FCY, which is closed under derived equivalence, so the NO of E-245/E-246 (R_a > n) refutes twisted FCY too and is a derived invariant. (3) 2201.04446 and 2606.15595 state "periodic Phi" only as a necessary condition for FCY. Periodic plus indefinite form means not piecewise hereditary (F-048, Ladkani math/0611201 Thm 3.4), so the searched region is the only non-vacuous one. No H-, F-, R- status changes; E-245/E-246 are neither contradicted nor a rediscovery. Literature summaries: `research/literature/2512.19873-serre-cyclotomic-algebras.md`, `research/literature/2012.11927-periodic-trivial-extensions-fcy.md`.

---

## E-250 — T10/T5, n = 9, pair 3060000 / 3304000, J = 0 key-kept moves, 7 + 7 balls (117 839 / 62 230): the dispatcher's README misread its log (26 353 / 15 401 are expansion counts); the children dropped for a `None` key are 9 and 11, all depth-7 leaves, and none can hide a meet at total <= 14; the 7 + 7 NO still tests nothing about the J = 0 premise
*2026-10-27* · **`timeout 10m .venv/bin/python workshop/rounds/090/toolsmith_nonekey.py scan|report` (recipe in `workshop/rounds/090/toolsmith.md`; about 35 min wall for both sides)** · *workshop round 090, toolsmith, refereed by experimentalist (accept, wording narrowed)*

Scope: n = 9, one pair; the complete depth-6 frontiers of both balls (19 999 and 11 355 parents) re-expanded after a rebuild to depth 6 (ball sizes 26 353 and 15 401 reproduce); depth 7 not rebuilt (checkpoints not committed); the referee re-ran side B only (11 of 11 reproduced; 11 299 of 11 355 parents scanned), side A (9) is read from the log and the author's output. Isomorphism by the meet's own test (relation nodes, signs not tracked).
Result: the run is the 7 + 7 join of `workshop/overnight/2026-10-26-join97/` (no meet at total <= 14, 0 WL-bucket iso tests). None-key drops (parallel-bundle product of factorials above the `canonicalKey` cap) are 9 (A) and 11 (B), 0 at depth <= 6, in 8 and 11 isomorphism classes with no isomorphic A-B pair, so the E-160 blind side does not limit this NO: no total <= 14 meet is hidden by dropped children. The NO has no power beyond the 3304000 move component: 2400230 ~ 3304000 is certified (E-238) yet E-226 found no 6 + 8 meet, the same total-14 statement. The inequivalence of 3060000 and 3304000 rests on F-010 (E-057) and E-238; J != 0 steps were refused, not walked, so the NO says nothing about the J = 0 premise (T10). Not measured: key-kept J != 0 steps among the depth-6 parents. The README of join97 was corrected in the same commit.

---

## E-249 — T10/T5, quiver level: one Oppermann mutation step M of a graded quiver Q at i has a loop at i iff Q has one at i (same degree); loops of M are exactly the classes (a)-(d); for Q acyclic with relation arrows of any degree the loops are the (c) loops, all at v != i and of degree >= 1; the 25 failing n = 7 parents (16 in class 1, 9 in class 2) are acyclic with relations, hence have no loop at i of any degree. Supersedes the headline of E-248
*2026-10-27* · **`.venv/bin/python workshop/rounds/090/theorist_relarrows.py rel` and `... parents` (outputs `theorist_relarrows_out.txt`, `theorist_relarrows_parents_out.txt`; the 25 parents are rebuilt by `workshop/rounds/050/toolsmith_collect.py`, about 440 s class 1, 335 s class 2)** · *workshop round 090, theorist, refereed by skeptic (accept; the revision of E-248)*

Scope: quiver level only (arrows, endpoints, degrees; no differential); the classification is for all graded Q and uses Steps 1-4 of arXiv:1504.02617v1. Machine: 2 000 random acyclic parents with degree-1 (some degree-2) relation arrows, n = 3..6, 9 020 one-step mutations (0 loops at i; 681 steps with a loop elsewhere, matching the predicted (c) set in all); iterated dg mutation depth <= 3 on 100 such parents. The skeptic re-ran every command including the 25-parent check on existing pickles; the pickle rebuild was not re-run. Not covered: whether (c) loops at other vertices matter for iterated steps (the repo passes to H_0 each step; this is procedure, not theorem), cyclic parents, other n.
Result: E-248's "no loop of degree >= 1 after one step" holds only for Q with all arrows in degree 0 and no relation arrows; a relation arrow omega of degree 1 parallel to a degree-0 arrow out of i gives a degree-1 loop at another vertex (the skeptic's counterexample reproduces). The E-235 hypothesis "no loop at i" is therefore verified for the 25 failing parents, so their failure is not a cancellation failure, and T10's loops-at-i item is closed for those 25 only. The E-216 remark is corrected: `CyclicDescendantsError` refuses on the Gabriel quiver of H_0, a different condition from Thm 1.1's "no degree-0 loop at i" on the dg quiver; they agree in effect for acyclic parents.

---

## E-248 — T10/T5, quiver-level classification of the loops of one Oppermann mutation step M of a graded quiver Q at i (Steps 1-4 of arXiv:1504.02617v1): a loop of M at i exists iff Q has one at i, with the same degree; for Q in degree 0 no loop of degree >= 1 after one step (consequences 2-4 of the submission), but a relation arrow omega of degree 1 parallel to a degree-0 arrow out of i gives a degree-1 loop at another vertex after one step; the closing of E-235's "loops of degree >= 1 at i" case for the 25 acyclic parents is NOT yet established (revision due) [superseded by E-249, round 090]
*2026-10-26* · **`timeout 10m .venv/bin/python workshop/rounds/089/theorist_loopreach.py`** (about 3 s) · *workshop round 089, theorist, refereed by skeptic (major revision; not promoted as a finding)*

Scope: quiver level only (the differential is not tracked); Part A 2 574 random one-step mutations of ungraded parents (n 2..5, cycles, parallel arrows, degrees 0..2) with 0 loops outside the hand classification (a)-(d) (1 434, 1 223, 146, 138); Part B iterated dg mutation of acyclic ungraded parents, depth <= 3 (21 915 nodes, 676 with a loop, all degree 1) and depth <= 4 (400 parents, 16 698 nodes, 1 404 with a loop); smallest iterated example A_3 (1 <- 0 -> 2) mutated at 1, 0, 2, 0. The skeptic reproduced all counts. Parents were never given degree-1 relation arrows (Construction `const.usual_algebra`, l. 291): the sample cannot test the non-hereditary case, and the skeptic's one-step counterexample (0 -> 1 -> 2 with the zero relation, omega: 0 -> 2 of degree 1, mutate at 0) gives a degree-1 loop at vertex 2. What survives: a loop at i needs a loop in Q at i; relation arrows are loops at i only for cyclic relations, so for acyclic parents-with-relations there is no loop at i. Required before E-235's case can be called closed: the 25 parents are acyclic as quivers with relations (named check), a relation-arrow variant of Parts A/B, the retitle, and the correction that E-216's refusal is a check on the Gabriel quiver of H_0, not on the dg quiver. Round 090 revision.

---

## E-247 — S-1, |orbit(B_n)| = n 2^(n-5) holds at n = 13..16 as well (forward orbit under orbit + mirror moves, closed, mirror-closed, n = 6..16); A_n not in B_n's orbit (trivial: A_n has no move)
*2026-10-26* · **`timeout 10m .venv/bin/python workshop/rounds/089/experimentalist_orb13.py 16`** (about 70 s; n <= 15 about 25 s, output `workshop/rounds/089/experimentalist_orb13_out.txt`, n = 16 `experimentalist_orb16_out.txt`) · *workshop round 089, experimentalist, refereed by toolsmith (minor revision, answered)*

Scope: n = 6..16 (rows 6..12 reproduce E-218); orbit sizes 3 328, 7 168, 15 360, 32 768 at n = 13..16, each equal to the prediction and to the recurrence a_n = 2 a_{n-1} + 2^(n-5); all orbits closed (limit 200 000 not reached) and mirror-closed. A fit to 11 lengths, unproved. The non-joining of A_n and B_n is trivial (A_n has no move) and says nothing about derived equivalence of A_n and B_n (known only at n = 9, 10). Refuted by any n >= 17 with a different count (n = 17 predicted 69 632, not run). Extends E-218.

---

## E-246 — T3/T8 Candidate C, nu^k P_l has more than n summands for every k <= 254, 74, 218 in the periodic groups of 45050400, 050404400, 040404000 (Phi-orders 84, 24, 72): S^a is not [b] on projectives for any a up to those bounds, including 1, 2, 3 times the Phi-order (objects only, GF(2^31-1))
*2026-10-26* · **`timeout 10m .venv/bin/python workshop/rounds/089/maverick_bimod.py 45050400 254`** (65 s; `040404000 218` 40 s, `050404400 74` 6 s; Serre check `maverick_check.py 45050400 12`; series in `workshop/rounds/089/maverick_rk_*.out`) · *workshop round 089, maverick, refereed by scholar (accept)*
*Erratum (workshop round 093):* the groups of 34504030, 50505000 and 45050400 are at n = 10, not n = 11 as in this heading (E-253, maverick).

Scope: three representatives (n = 10, 11, 11 as the submission counts vertices; E-245 calls all three n = 11 groups); objects nu^k P_l only, exact over one prime, finite K (larger a is extrapolation); the method is nu X = X tensor Q with Q the minimal projective bimodule resolution of D(Lambda), validated against E-245's series (34504030, 50505000, 334504030, 444444400, 555555000, 30302, D_10) and by a Serre-duality check, 0 mismatches over k <= 12 (referee re-ran 45050400 only). Min R_k (k >= 1) = 27, 30, 27 against n; R_{ma} = c m + e for m = 1..3 is observed, not proved. Decides the three groups E-245 left undecided: all six periodic indefinite groups tested other than D_10 and the 535 group are not FCY on projectives. Optional gaps: no second prime; the bar-method agreement (about 150 values) not itemised.

---

## E-245 — T3/T8 Candidate C, serre-functor rank growth on projectives: in the n = 11 group 535 (kA_11/rad^4, kA_11/rad^5, 033450000) nu^15 P_l = P_l[16] for every l; in 34504030 (k <= 20), 50505000 (k <= 16) and 334504030 (k <= 24), all Phi^a = -I with signature (2,0,*), nu^k P_l has more than n summands for every k tested, so S^a is not [b] on projectives; objects only, 45050400, 050404400, 040404000 undecided
*2026-10-25* · **`timeout 10m .venv/bin/python workshop/rounds/087/scholar_rankgrowth.py`** (arguments and the other commands in `workshop/rounds/087/scholar.md`, Reproduction; Serre-duality cross-check `scholar_serre_check.py`, global dimensions `scholar_gldim.py`, certificates saved as `scholar_cert_*.out`) · *workshop round 087, scholar, refereed by skeptic (minor revision, response done)*
*Erratum (workshop round 093):* the groups of 34504030, 50505000 and 45050400 are at n = 10, not n = 11 as in this heading (E-253, maverick).

Scope: n = 10 and 11; K = 7..24 applications of nu over GF(2^31-1); objects nu^k P_l only, not functors; growth read from at most 24 terms, extrapolation beyond is not claimed. Controls: 30302 (non-periodic, grows by about 1.6 per step), 90000000 / 00000030 (derived D_10, returns to 10 at k = 9). The 535-group result is positive on projectives only (functor-level isomorphism not checked); the rad^5 and 033450000 certificate outputs are the stored outputs of the original runs. Independent check by the referee: Serre-duality cohomology test, 0 mismatches for 34504030 (k <= 6), 50505000 (k <= 6), 334504030 (k <= 4), 30302 (k <= 5), 555555000 (k <= 3).

A periodic Coxeter transformation does not give fractional Calabi-Yau: if S^a = [b] then R_a = n (R_k = total summands of the minimal complexes nu^k P_l). Found R_15 = 11 with nu^15 P_l = P_l[16] in the 535 group, and R_k > n for every k tested in the three (2,0,*) groups above (e.g. 34504030: R_9 = 124, R_18 = 244), in particular at k = the Phi-order. Refutation of S^a ~ [b] at the object level suffices. 45050400 (13 terms against order 84), 050404400 (7 against 24), 040404000 (7 against 72) are undecided. The phi(m) misprint in arXiv:1310.1557 was already recorded (literature/1310.1557-algebras-of-cyclotomic-type.md lines 35-42). Refines E-231 (rad^4 and rad^5 FCY status: now FCY on projectives, as 16/15) and bears on E-190, E-209, E-242: the Cartan-level lattice test cannot see this, and a rank-growth NO has power where the Cartan NO had none.

---

## E-244 — T10, n = 9, the 3304000 ball to depth 6 (11 355 parents, perI-flagged steps only): 6 key-kept perI J != 0 steps, all real; their children fall in 3 isomorphism classes and five of the six children join 3304000 by J = 0 moves at total 6 to 8 (iso meets); the depth-6 scan fits in commands of at most 10 minutes
*2026-10-25* · **`timeout 10m .venv/bin/python -u -W ignore workshop/rounds/087/toolsmith_d6scan.py --plan`** then the build, parents, scan and join commands in `workshop/rounds/087/toolsmith.md`, Reproduction (checkpointed, `--budget-hours`, exit 2 = rerun; about 11 min build in two commands, 4 scan shards of 1 to 2.5 min) · *workshop round 087, toolsmith, refereed by experimentalist (minor revision, response done)*

Scope: n = 9, root 3304000 (key equal to 3060000, E-239), E-212 `moves` ball to depth 6 (15 401 nodes; ball sizes 1, 11, 64, 282, 1088, 4046, 15 401 stated from the build, not saved), the 11 355 depth-6 parents only (depth <= 5 is E-239); perI-flagged gate-admissible F/R steps; key-kept = child key equals the class key; join = J = 0 chain with iso meet, children joined: indices 4606 (total 8), 8063 (6), 8170 (7), 8196 (7), 11123 (6); 8427 not run; generation by T assumed; 3060000 at depth 6 not run; the build and scan were reproduced by the referee on sub-ranges and from the author's pickles, not rebuilt.

1 824 key-moved and 6 key-kept perI candidate steps among 11 355 parents (0.053%; depth 5: 1 of 2 958, E-239; 3060000 depth 5: 10 of 4 770, E-234; no rate comparison between roots claimed, events are not independent). All six fail `tiltingPlus` with Hom(T,T[-1]) nonzero; the 6 children fall in 3 isomorphism classes. Same conclusion as E-234 and E-239: J != 0 key-kept steps exist at depth 6 and join the root by J = 0 moves; no NO-capable test is provided (these joins are J = 0). The shard table and the six join lists are in `toolsmith_d6scan_out.txt`.

---

## E-243 — T4 / H-020 (H1 of E-159), width 5, length 10, one cell: for the stored `VERIFIED_MOVES` sequences an independent silting-mutation engine (no repo mutation code) gives End(T) = the predicted LNA in 1 008 of 1 008 applications; three controls each reject all 1 008; this audits sequence-to-End, not the rule table
*2026-10-25* · **`timeout 10m .venv/bin/python workshop/rounds/087/skeptic_homotopy.py 10 5 run 0 -1`** (14 s; other modes and cells, calibration, and the untruncated log `skeptic_homotopy_full.out` in `workshop/rounds/087/skeptic.md`, Reproduction) · *workshop round 087, skeptic, refereed by theorist (minor revision, response done)*

Scope: floating `VERIFIED_MOVES` of width 5 (24 rules), length 10, every rule at every window and every LNA, 1 008 applications; extra cells w5 L11 (3 168), w4 L10 (528), w4 L11 (1 716), all OK. Own engine in K^b(proj A) over GF(32003); Hom(T,T[k]) = 0 tested over the full degree span (largest |k| needed 2); generation of K^b(proj A) by T is inherited from silting mutation and not tested (Aihara-Iyama citation UNVERIFIED); the side/sign convention was fixed on width 3 and 4 cells at L = 6..8 (the mirror convention also gives 1 008 of 1 008). Controls: wrong claimed result (1 008 rejected), wrong sequence (826 NOTTILTING, 98 DIM, 84 NOTLINE), a different LNA with the same Coxeter polynomial (1 008 rejected, a real NO where E-207's Coxeter test has none). Not covered: anchored rules, widths 6..11, lengths above 11, the rule table itself (read, not re-derived).

Strengthens E-207 for H-020's H1 at this cell: the stored sequences have the predicted endomorphism algebra, checked without the repo's mutation engine. No H- status changes.

---

## E-242 — T3/T8 Candidate C, n = 12 only, Cartan-lattice level: in all 8 Coxeter-key groups holding indefinite periodic-Phi LNAs (8 745 LNAs of 58 786) every other member (8 737 of 8 737) is Cartan-congruent to the group's first indefinite periodic member by an exact integer P; no key-equal Cartan-incongruent pair exists there, so the Cartan-level NO still has no demonstrated power
*2026-10-25* · **`.venv/bin/python workshop/rounds/086/maverick_scan.py 12`** (about 140 s, writes the pickle; path in `$MAVERICK_PKL` or the temp dir), then **`timeout 10m .venv/bin/python workshop/rounds/086/maverick_pairs.py 12 2`** (8 737 isometry searches, 445 s in the referee's re-run, all YES, no NO, timeout or inconclusive) · *workshop round 086, maverick, refereed by skeptic (minor revision, response done)*

Scope: n = 12 only; LNAs with Phi^m = I for m <= 200 and G = C^-1 + C^-T indefinite; congruence checked as P^T G_b P = G_a with P M_a = M_b P (on (G, Phi); gives C since det(I - Phi) != 0 for all 8 745), det +-1, node cap 2e6 never hit. Key group 1 has 3 837 members, 1 537 definite periodic and excluded from the comparison. The 46 698 indefinite non-periodic LNAs and the Phi^a = -I-only cases are not covered. Lattice level only, not derived equivalence. Extends E-232 (n = 11 groups) and answers its request for an n = 12 control: there is none to find, so the Cartan-level NO is still untested. n = 13 (208 012 LNAs, est. 40 min) sized, not run; proposal only.

## E-241 — T7 / H-010, pair (8:3)(9:3), margin 2, k = 4 (two cells also margin 3), m = 2 bystanders only: 5 of 5 sampled two-bystander cells (each bystander sharing <= 1 arrow with the pair) do not lower the overlap below 2; 3 of 3 completed run-of-three controls lower it to 0; H-010 is not contradicted
*2026-10-25* · **`timeout 10m .venv/bin/python workshop/rounds/086/experimentalist_k4.py 4 2 "11,2:12,2" --jobs 1`** (170 s; other cells 5-9 min, five commands in `workshop/rounds/086/experimentalist.md`) · *workshop round 086, experimentalist, refereed by theorist (minor revision, response done)*

Scope: capped sample, one pair shape, 5 of the 18 E-230 bystander cells (m = 2) at k = 4; margin 3 cells (11,2)(12,2), (6,2)(7,2) reach 24 LNAs against 23 at margin 2, none lower. Every cell contains a run of three in bystanders plus pair jointly (the pair is a run of four); in 2 of 5 cells ((11,2)(12,2), (6,2)(7,2)) the two bystanders alone also form a run of three and still stay at 2; the other 3 test only "no single bystander is a run of three" (`experimentalist_jointrun.py`). Controls (7,3)(12,2), (10,3)(5,2), (6,4)(12,2) reach 0; (10,4)(5,2) timed out (no verdict); least k at which controls lower not recorded. Not covered: k >= 5, margin > 3, m >= 3 non-controls at k = 4, other pair shapes; the 23/30/40 reached counts unexplained. Extends E-230 (k = 3) and E-152.

## E-240 — T5, Anick's Lemma A as used in E-235, monomial case: for disjoint arrow sets X1 and Y (D = 0 on arrows, base k^n) T<theta> -> T/(xy) is a quasi-isomorphism by a skeleton decomposition (sites cannot overlap, D keeps skeletons, each skeleton with a site is contractible); 13 748 exact-rank cells, 300 random quivers n <= 5, 0 mismatches; a shared-arrow control fails on 164 of 215
*2026-10-25* · **`timeout 10m .venv/bin/python -u workshop/rounds/086/theorist_lemmaA.py 60 6 1`** (40 s; the referee's re-run is byte-identical to `theorist_lemmaA_out.txt`) · *workshop round 086, theorist, refereed by skeptic (accept)*

Scope: the proof is for all weights (splitting per weight); machine check n = 1..5, at most 6 arrows, degrees 0..2, weight <= 6, GF(1000003). Proof checked line by line by the referee, no gap. It does not show that E-235's step 4 lands in these hypotheses (D = 0 on spectators after gr_G): until that check is done, E-235's "modulo the cited Anick lemma" is discharged for the monomial step only conditionally. Not covered: loops of degree >= 1 at i (d_1 non-monomial), "d lowers ||.|| by 1", d^2 = 0 beyond E-202, journal version. Anick's theorem number stays UNVERIFIED (E-237) and is not needed for this step.

## E-239 — T10, n = 9, the 3304000 ball to depth 5 (2 958 parents, perI-flagged steps only): one key-kept perI J != 0 step (index 2026, 1 of 354 flagged candidates), real, child joins 3304000 at total 6 (iso meet); the 10 E-234 children fall in 8 isomorphism classes, not 10 (11 steps of the 3060000 ball give 8 classes); no rate comparison between the two roots claimed
*2026-10-24* · **`timeout 10m .venv/bin/python -u -W ignore workshop/rounds/085/toolsmith_d5scan.py build 3304000 /tmp/ts85/par5.pkl`**, then `scan`, `toolsmith_d5pkl.py`, `skeptic_join.py` (round 082), `toolsmith_distinct.py` (full chain in `workshop/rounds/085/toolsmith.md`; build 116 s, scan 2 x about 35 s) · *workshop round 085, toolsmith, refereed by theorist (minor revision, response done)*

Scope: n = 9, root 3304000 (Coxeter key equal to 3060000's, E-057/F-010), E-212 `moves` ball to depth 5, the 2 958 nodes at depth 5 as parents; only perI-flagged gate-admissible F/R steps (counts flagged-and-kept steps, not all J != 0 steps); Hom placements S = -1, 0; generation by T assumed (E-168); join and iso meet are Hom+Cartan+iso consistency (E-228: no NO power); not covered: depth 6, J != 0 steps not flagged by perI, other roots.

The single hit: path F2 R8 R9 R7 R7, step R at v = 7; tiltingPlus False; at S = -1 Hom(T,T[-1]) = 2 at (5,7), (8,7) and Hom(T,T[1]) = 0; at S = 0 Hom(T,T[-1]) = 1 at (7,1), Hom(T,T[1]) = 1 at (3,7); End(T) dims = Cartan(child)^T. Child ball (543 nodes at depth 3) meets the root ball at total 6 (child R2 || root F2 F1 F6 F5 F2), Hom-verified, iso meet. Referee reran build, scan, Hom, join and distinctness with the same counts. Distinctness (answers E-234's open item): the 10 children of E-234 are in 8 isomorphism classes up to vertex relabelling ({1915, 4722} and {1970, 2003} merge); E-233's child joins {1915, 4722}; the 3304000 child is isomorphic to none of the 11. Events sit in a shared diamond shape (R at vertex 8), so they are not independent and 1 of 2 958 against 10 of 4 770 supports no rate statement.

Consequence: E-204's "no J != 0 step enters the balls" is false for both roots (E-229 depth <= 4 counts unchanged). The J = 0 premise is not contradicted: the step stays in its own class.

## E-238 — T10, n = 9 (soundness repeated at n = 8), LNAs only: Fosse's quipu theorem carried over Hom-verified `lnaMoves` edges certifies 2400230 ~ 3304000 with no Cartan data, so E-226's 6 + 8 no-meet is a gap in the J = 0 key-kept move set; power table over 380 move components: 1 002 key-equal pairs same name, 32 different name, 0 conflicts in 1 430 rows, 7 149 pairs unnamed
*2026-10-24* · **`timeout 10m .venv/bin/python -W ignore workshop/rounds/085/skeptic_cert.py 9`** (5 min 18 s; also `skeptic_hom.py comp` 2 s, `all` 88 s, `skeptic_tree.py`, `skeptic_cert.py 8` 1 min) · *workshop round 085, skeptic, refereed by experimentalist (minor revision, response done)*

Scope: LNAs only (no certificate exists in the repo for tilted non-LNA algebras); components of the `lnaMoves` graph (380 at n = 9, 69 at n = 8), not F-047's 48 orbits; names and tree test share one code path (soundness evidence is the 0 conflicts, not a second implementation); n = 10 not run.

3060000 names to P^(1,0,1)_(1,4) directly; 3304000 has overlapping relations (theorem silent), is joined by `lnaMoves` to 3004000 / 3024000 (named P^(1,1,2)_(1,2)); 2400230 names to the same quipu directly. The inequivalence of 3060000 and 3304000 was already recorded (F-010, E-057 Ladkani Cor 3.15, F-047; inversion F-003): not new. New: 2400230 ~ 3304000 is certified (E-226 called it naming only), the power table, and Hom verification of the move graph: the 8 directed edges of the 3304000 component and all 2 935 edges of the 1 430 n = 9 rows pass (Hom(T,T[+-1]) = 0, End(T) = Cartan(child)^T, 0 failures). n = 8: 429 rows, 69 components, 0 conflicts, 165 / 0 / 73. Consequence: the F-010 NO (E-219, E-226) has power only inside the 3304000 move component; the theorem, not the search, carries the inequivalence; the certificate cannot test the J = 0 premise. Not claimed: E-212 was meant to join every equivalent key-equal LNA.

## E-237 — T5, Anick's Lemma A (as used in E-235) has no obtainable theorem number: UNVERIFIED; nearest source Loefwall arXiv:1711.03644v2 Sect. 3, Remark 3.4 and an unnumbered paragraph at l. 730 (free algebras over a field); and F-047's 2400230 ~ 3304000 rests on lnaMoves (computed) plus Fosse's thm:QuipuToAn "if" (cited), not naming alone
*2026-10-24* · **`.venv/bin/python workshop/rounds/085/scholar_quipu.py`** (2 s; fetch `curl -sL https://arxiv.org/e-print/1711.03644`) · *workshop round 085, scholar, refereed by maverick (minor revision, response done)*

Scope: arXiv:1711.03644v2 and math/0601421 read in LaTeX; Anick 1982/1986 and Halperin-Lemaire 1987 not reachable; Bardzell/Anick resolutions over a semisimple base unsearched; n = 9, three classes; quipu tests run (127 passed, 65 s).

E-235 should cite Lemma A as "Anick (monomial case), via Loefwall Rem 3.4 and l. 730; original number UNVERIFIED". Three mismatches with E-235's use: the source is over a field, not a semisimple base with composability; "common beginning and ending" read as Anick's overlap condition is the author's inference; the acyclicity is used after a filtration (the theorist's step). math/0601421's "Halperin-Lemaire Theorem 3.3" is a different statement. Part 2: 3304000 is not almost separate; 3304000 ~ 3004000 / 3024000 by `lnaMoves`; 3004000, 3024000 and 2400230 share a quipu (Fosse "if"); `classPreservingOrbit` closures do not join them (sizes 2, 3, 3), a coverage limit inside one Fosse class. F-047 never claimed the two orbits inequivalent; only E-226's "unexplained" changes. Overlaps E-238 (the skeptic's certificate reaches the same conclusion, with Hom-verified edges).

## E-236 — S-1 class-level sizing, lone-3 key classes at n = 11, 12, 13: `derivedOrbits(14)` measured at 319 s and 467 MB (742 900 rows, 188 093 orbits); `derivedOrbits(15)` predicted (not run) at about 20 min and 1.7 GB; the key-level K-threshold law reproduces (K0 = 3 / 4 for the two n = 11 classes, 4 at n = 12 (3,5), 5 at n = 13 (4,5) as E-141), the orbit-level image counts (2 to 3 `derivedOrbits(n-1)` orbits at the threshold) leave the law undecided at class level
*2026-10-23* · **`timeout 10m .venv/bin/python workshop/rounds/083/experimentalist_size.py 14`** (319 s; also `experimentalist_sample15.py` about 90 s, `experimentalist_classlaw.py 11 --ext` 29 s, `12` 120 s, `13 --ext` 527 s) · *workshop round 083, experimentalist, refereed by theorist (minor revision, response done)*

Scope: lone-3 key classes only; n = 11, 12, 13; "class level" = `derivedOrbits(n-1)` orbit of the deleted image, a lower bound for the derived class (orbit is not class, F-046); every n = 15 figure is a prediction from a 3000-row sample (n = 12..14 predicted within 6%), none measured; Stage A pickle time unmeasured; the n = 11 `procedure` join of the image orbits not run.
Result: sizes as above. Key level: n = 11 (3,4) 2 keys at K >= 3, 1 at K >= 4; (2,5) one key from K >= 3; n = 12 (3,5) 2 keys at K >= 3, 1 at K >= 4; n = 13 (4,5) 2 keys at K >= 4, 1 at K >= 5 (E-146 predicted 4, E-141 refuted it), (3,6) one key from K >= 4. Orbit level: n = 11 at K >= 3 (0,7) 1 orbit, (1,6) 1, (2,5) 2, (3,4) 3; n = 12 (3,5) orbits 97 / 17 / 3 / 3 for K >= 2..5 (mostly a coverage effect); n = 13 (3,6) 15 orbits at K >= 4, 3 at K >= 5 with one key throughout. Whether the 2 to 3 orbits are one class is open. Shard plan (proposal only, nothing approved): Stage A `derivedOrbits(14)` one job (about 6 min), Stage B the 24 key shards of E-224 (about 3.8 min each), Stage C small lookup. Key-level numbers are rediscoveries of E-146 / E-141 / E-120 / E-135.

---

## E-235 — T5, Prop. 7.6 of arXiv:1504.02617v1: the dg cancellation kM -> N is a quasi-isomorphism for any non-negatively graded parent with no loop at i of any degree (D(i) acyclicity not used), a proof modulo the cited Anick / Halperin-Lemaire lemma and the printed-degree fact that d lowers ||.|| by 1, machine-checked on about 16 000 letters and toys with one and two (phi, alpha) pairs (v1 LaTeX only; loops of degree >= 1 at i not covered)
*2026-10-23* · **`.venv/bin/python workshop/rounds/083/theorist_starfilt.py 400 12`** (1 s; also `theorist_omega.py`, `experimentalist_omega.py`) · *workshop round 083, theorist, refereed by experimentalist (minor revision, response done)*

Scope: v1 only (journal version UNVERIFIED); proof is NOT fully rigorous: Lemma A (no-overlap quadratic monomials are strongly free, Anick; Halperin-Lemaire) is cited and its theorem number is unvetted, omega-monotonicity (omega = degree + star count) is read off the printed degrees and machine-checked (1 500 parents, 15 966 letters, 0 violations; referee 600 parents, 6 454 letters), the star-count shape on 4 249 letters; toys to weight 12 (one pair, 755 cells) and 15 (two pairs, 377 cells, d_1 only); loops at i of degree >= 1 excluded (the control shows the d_1 shape fails there on 6 968 of 10 206 loop letters).
Result: under (H) = non-negative grading, no loop at i, the gr d = d_1 reduction plus a W-count filtration reduces cancellation to Lemma A, so acyclicity of D(i) is not needed for cancellation; every parent behind `noCycles` (search.py l. 377 / 420) is acyclic and satisfies (H). E-211 satisfies (H): its failure is step 7, not cancellation. Consistent with E-214, E-217, E-227 (E-227's "no overlap lemma printed" gets the order omega that makes it an Anick hypothesis). Not shown: d^2 = 0 beyond E-202, W1 / W2 of E-217, Thm 7.5, Constr. 2.2 for repo parents.

---

## E-234 — T10, n = 9 F-010 root 3060000: the 4 770 depth-5 parents of the E-212-moves ball hold 10 key-kept `perI` J != 0 steps (0.21% of parents, 10 of 640 flagged candidates), each fails `tiltingPlus` with Hom(T,T[-1]) total 2 to 4, and each child joins 3060000 by J = 0 moves at total 7 or 8 with an isomorphic meet (Hom+Cartan consistent only); with E-233's depth-4 step, 11 in the ball; 3304000, depth 6 and child distinctness not covered
*2026-10-23* · **`timeout 10m .venv/bin/python -u -W ignore workshop/rounds/083/toolsmith_d5scan.py build 3060000 /tmp/ts83/par5.pkl`** (167 s), then `scan` in 3 shards (32-40 s each), `toolsmith_d5pkl.py`, `workshop/rounds/082/skeptic_kept.py test`, `skeptic_join.py side R / side C / meet` (commands in `workshop/rounds/083/toolsmith.md`) · *workshop round 083, toolsmith, refereed by skeptic (accept)*

Scope: n = 9, root 3060000 only, ball depth 5 (6 354 nodes, 4 770 at depth 5), `perI`-flagged gate-admissible F / R steps only, key-kept = child key equals class key, Hom at the S = -1, 0 placements of `stepTest`, joins to a depth-5 root ball with a depth-3 child ball (totals are upper bounds), generation by T assumed (E-168); positive control: the E-233 parent returns R 8 kept. Referee re-ran the build, three shards and the five joins that were only on the terminal (same 10 indices, totals 8, 8, 7, 7, 7).
Result: 10 key-kept J != 0 steps (9 are R at vertex 8 or its relabelled images, one R at vertex 1), none leaves the J = 0 class of 3060000; "none leaves" would be refuted by a non-joining child. Two children (indices 1915, 4722) have the same child-ball sizes as E-233's, so the 10 are not shown pairwise distinct. Consequence: E-204's "no J != 0 step enters the balls" is false at depth 5 for perI-flagged steps in this ball (E-233 had found one at depth 4); the J = 0 NO of E-219 / E-226 is unchanged (all 10 children are inside the 3060000 class; 3304000 not scanned).

---

## E-233 — n = 9 F-010 root 3060000: the one key-kept `perI` J != 0 step of E-229 (parent depth 4, path F1 R9 R8 R8, R at v = 8) is a real J != 0 step (fails `tiltingPlus`; Hom(T,T[-1]) = 3 in degrees (-1,0), Hom(T,T[1]) = 1 in (0,1)), and its child is joined to 3060000 by J = 0 moves at total 7 with an isomorphic meet (Hom+Cartan consistent only); one event among parents of depth <= 4, no rate; E-204's n = 9 sentence located in pure-F / pure-R walks (code reading, 057 walk not rerun)
*2026-10-23* · **`timeout 10m .venv/bin/python -u -W ignore workshop/rounds/082/skeptic_kept.py find 3060000 5 workshop/rounds/082/skeptic_kept.pkl`** (about 160 s), then `skeptic_kept.py test`, `skeptic_join.py side ...` and `meet` (commands in `workshop/rounds/082/skeptic.md`) · *workshop round 082, skeptic, refereed by scholar (minor revision, response done)*

Scope: n = 9, root 3060000, E-212 `moves`, balls to depth 5 (child 13 982, root 6 354, 3304000 4 046, parent 5 242 to depth 4); depth-5 parents not scanned; only the two degree placements (-1,0) and (0,1) of the one-vertex R step tested; "joined" = J = 0 chain with isomorphic meet, 7 an upper bound; generation of K^b(proj) by T assumed (E-168); Hom+Cartan has no NO power (E-228), the isomorphism meet is the check.
Result: corrects E-229's "also passes tiltingPlus-J" (a print label): the step fails `tiltingPlus` and Hom. Child C joined to 3060000 at total 7 (C: R1 R3; 3060000: F1 F7 F6 F5 F4) and to its parent at total 6; no meet with the 3304000 ball at 5 + 5 (adds nothing to E-219 / E-226). The step lands inside the J = 0 class (mild positive for the premise, n = 1) and is not a premise test (its join is J = 0). E-204's "no J != 0 step enters the balls" comes from round-057 pure-F / pure-R walks, which contain no mixed F R R R path: compatible, by code reading. Open: depth-5 parents and a rate; why Hom(T,T[-1]) = 3 over vertices 4, 5, 6 still lands in the class.

---

## E-232 — T3/T8 Candidate C, n = 11 15-group: the 8 non-identity orbit+mirror representatives (plus the identity) are each Cartan-congruent to representative 0 by an explicit integer P (P^T G_b P = G_a, P M_a = M_b P, P C_a P^T = C_b, exact) on the full indefinite lattice; Cartan data cannot split the group (idea level; Cartan level only; NO power beyond signature not shown)
*2026-10-23* · **`timeout 10m .venv/bin/python workshop/rounds/082/maverick_fulliso.py`** (also `maverick_eigsig.py`, `maverick_fulliso_ctl.py`, `maverick_phash.py`; about 32 s each, mostly the `derivedOrbits` load) · *workshop round 082, maverick, refereed by experimentalist (minor revision, response done)*

Scope: n = 11, the one 15-group (signature (9,2)); representative 0 = 334504030 against reps 1..8 (keys in `workshop/rounds/082/maverick_P.txt`, with sha256 of each P and one P in full); n = 10 pair 50505000 / 34504030 as a YES control. Cartan-lattice level: a YES is not a derived equivalence. Stage 4 (a J = 0 join search) not run.
Result: 8 of 8 non-identity YES (the identity is YES by construction), 4 generators and 138 search nodes each, node cap 2 000 000 not hit, H-norm bound 2.4583; the nine Cartan matrices are pairwise distinct. The per-eigenvalue signature profile is one and the same for all 15 members (negative at angles 1/14, 13/14), so the cheaper NO does not fire. This runs the full-lattice stage that E-215 listed as not run (rank-6 indefinite piece and glue); E-209's Z-conjugacy of Phi is now upgraded to an equivariant isometry of the Cartan lattices. NO controls ((G,M) vs (G,M^5): NO at n = 10 and n = 11) are signature-level only: no pair of equal key and profile that is Cartan-incongruent is known, so the power of a YES beyond signature is not demonstrated (referee's item 5, next round: look for one at n = 12, 13).

---

## E-231 — T3/T8 Candidate C, literature: of arXiv:0911.5137 and 1310.1557 only, neither gives more than necessary conditions at n = 11 (Phi periodic; Phi^a = (-1)^(a+b) I); no periodic => fractionally Calabi-Yau statement; Cor 1.9 of 0911.5137 gives only kA_11 at prime n; period table of the four n = 11 groups (535, 64, 24, 15)
*2026-10-23* · **`timeout 10m .venv/bin/python workshop/rounds/082/scholar_cyclo.py 11`** (19 s) · *workshop round 082, scholar, refereed by theorist (minor revision, response done)*

Scope: the two papers only (Happel-Seidel, Lenzing-de la Peña and others not checked, UNVERIFIED); theorem numbers matched to the arXiv LaTeX of both (0911.5137 `tensor.tex`, 1310.1557 `Algebras_cyclotomic_type_05.2013.tex`); numerics at n = 11 over the 638 periodic-Phi indefinite LNAs; no object-level S^a computed.
Result: 1310.1557 Thm 2(a) (FCY => Phi periodic) and Lemma 2.9 are necessary conditions only; Thm 2(b) needs every component of the class quiver to be a tube. By multiplicativity of rank in the constructions of 0911.5137 and primality of 11, the only FCY LNA they give at n = 11 is the Dynkin kA_11. Orders of Phi: 535: 30, 64: 72, 24: 24, 15: 42 (= lcm of the cyclotomic indices, not lcm phi(m): the misprint already recorded in `research/literature/1310.1557-algebras-of-cyclotomic-type.md`). Windows Phi^a = +-I are minimal a; only the 535 and 15 groups admit an odd a + b (half period). The 535 group contains kA_11/rad^4 and rad^5 (FCY status UNVERIFIED). Mostly a rediscovery of the existing literature summaries (no error found there); new: the theorem-number audit and the per-group windows. Suggested object-level test with NO power: growth of the total rank of the minimal complexes nu^k P_i (not run).

---

## E-230 — T7 / H-010 at k = 3, margin 2, pair (8:3)(9:3), two bystanders (m <= 3, starts 6..12): 14 of 16 admissible cells (plus 2 vacuous, reaching 0 and 1 LNA) stay at overlap 2; a run-of-three bystander plus a second bystander lowers to 0 in 6 of 6 controls (2 touching the run); H-010 stays SUPPORTED (capped sample, no proof)
*2026-10-22* · **`.venv/bin/python workshop/rounds/081/theorist_twoby.py`** (also `theorist_twoby_rest.py`, `theorist_twoby_ctrl.py`, `theorist_twoby_ctrl2.py`; about 100 s per cell) · *workshop round 081, theorist, refereed by scholar (minor revision, response done)*

Scope: pair (8:3)(9:3) only, bystanders (t:m), m in {2,3}, t in 6..12, each sharing <= 1 arrow with the pair; sequences of <= 3 mutations at vertices within 2 of the pattern (`lnaMoves.localMutationSequences`, as E-152). Not covered: k >= 4, margin > 2, m = 4, other pair shapes, two bystanders forming a run with the pair jointly, any proof.
Result: no admissible placement reaches an LNA of maximum overlap < 2; the 3 cells where the bystanders touch each other also stay at 2. Two cells are vacuous ((6,3)(11,3) reached 0 LNAs lowered, (6,3)(12,3) reached 1), so the count is 14 real tests. Controls with a run-of-three bystander (7,3) or (10,3) plus a second bystander reach overlap 0 in 6 of 6 (4 far: 8 lowering LNAs each; touching: (7,3)+(5,3) 3 of 4 LNAs, (10,3)+(12,2) 6 of 12). This fills the "nothing for two bystanders" gap of E-152 at this one cell. The tables and counts are in `theorist.md`; the referee re-ran two cells and matched.

---

## E-229 — n = 9 F-010 pair 3060000 vs 3304000: E-219's 0.6% "J != 0" candidates (99 of 16 573 and 69 of 10 564 gate candidates, balls to depth 5) split by key: 3304000 all 69 move the key, 3060000 has one key-kept `perI`-flagged J != 0 step (parent depth 4); the older "no J != 0 step enters the balls" is not shown compatible; 7 + 7 sized at an estimated 2 h, not run
*2026-10-22* · **`timeout 10m .venv/bin/python -u -W ignore workshop/rounds/081/experimentalist_jkey.py 3060000 5 560`** (and `... 3304000 5 520`; 3-4 min each unloaded) · *workshop round 081, experimentalist, refereed by skeptic (minor revision, response done)*

Scope: n = 9, two roots, E-212 `moves`; "J != 0" means the `perI` flag at the gate, not a Hom test (the kept step also passes `tiltingPlus`-J, so whether it is a real J != 0 step is open) [corrected by E-233: the step fails `tiltingPlus` and Hom, a real J != 0 step]; one event cannot give a rate. The J = 0 NO of E-219/E-226 is unchanged (the kept child is not in the J = 0 ball).
Result: counts reproduce E-219 exactly and the skeptic's rerun. First `perI` candidate at parent depth 3 (3060000: 8, all moved), 91 at depth 4 (1 kept); 3304000: 6 at depth 3, 63 at depth 4, none kept. E-204's n = 9 sentence (line 180, depth-7 reach sets of J = 0 vs gate + key identical) may use another move set: compatibility unchecked. Driver `experimentalist_join97.py` takes `--budget-hours` (tested at 0 only); the times (about 0.7-0.9 h per larger ball, meet 0.5-1 h unsized) are estimates. Open: Hom-test the kept step.

---

## E-228 — n = 7, key class 2: seeds 1 and 8 of `classes[base]` joined by a 4-edge J = 0 chain (F6 | R5 R5 R6, pieces Hom-consistent, meet by the necessary sign-aware iso test); the 11-edge E-222 rep 2 chain replayed in one process; record 6 of E-212 pieces verified separately; the Hom+Cartan test alone showed no NO power on 26 key-kept corruptions (the meet iso rejected all 26)
*2026-10-22* · **`timeout 10m .venv/bin/python -W ignore workshop/rounds/081/toolsmith_seedlink.py 2 3 3`** (also `toolsmith_rec6.py`, `toolsmith_chain11.py`; collect step `workshop/rounds/049/toolsmith_collect.py 7 2 20000 /tmp/ts73/c2.pkl 100`, about 410 s) · *workshop round 081, toolsmith, refereed by skeptic (minor revision, response done)*

Scope: n = 7, class 2 only; balls of depth 3 from each of two seeds (not the whole class); J = 0 premise plus generation (E-168) assumed; each edge checked seed -> end (one process, no composed vertex map); class 1 and other seed pairs not run.
Result: the seed-to-seed link left open by E-222 (rep 2, seeds 1 vs 8) and by E-212 (record 6) exists, so under the premise all four E-222 reps have parent ~ child by explicit chains and class 2 is 9 of 9 at the E-212 level; the old miss was the labelled `canonicalKey` meet (E-164 effect, pooled balls hid the link). Hom(T,T[+-1]) = 0 and dim Hom = Cartan on every edge, but swapping one move gave 52 corruptions, 26 NOSTEP, 0 Hom+Cartan rejections, 26 failing the meet iso: "Hom-verified" is a consistency check here, not evidence of the premise.

---

## E-227 — Prop. 7.6 of Oppermann (arXiv:1504.02617v1): printed statement has no hypothesis beyond Thm 1.1's and no "leading words never overlap" step; the two printed words have no combinatorial overlap, which is not an Anick/Gröbner hypothesis; dg inertness of the cancellation not proved (reading of v1 only; rediscovery of E-214, E-220)
*2026-10-21* · **`sed -n 1023,1045p research/literature/sources/1504.02617v1-oppermann-quivers-silting-mutation.tex`** (reading; no script) · *workshop round 079, scholar, refereed by theorist (minor revision, response done)*

Scope: v1 only (journal version not seen, UNVERIFIED); the unnumbered proposition l. 1027-1033 is "7.6" by counting (as E-214, E-196). The claim is about the printed statement and the repo's step set (the recorded 44 paths of E-168, or steps passing the `mutateAtVertex` refusal of E-222), not every cyclic parent or direct caller.
Result: the proof (l. 1034-1041) is a degree filtration and a cancellation of the pairs phi alpha^{-1}; nothing on cycles, finite dimension, J or parallel arrows; hypotheses are those of Thm 1.1 (l. 263-264) and Setup (l. 283). `grep -i "overlap|leading|inert|Anick|Gröbner"` returns only l. 1041 (the English word "leading"). The generators phi, alpha phi, alpha^* are distinct arrow families (Steps 1-4, l. 283-365); every printed leading word is (non-star)(star), so the two words cannot overlap as words. Without a well-founded order putting each leading word above its rest this is not an Anick/Gröbner hypothesis and says nothing about inertness. Mostly already recorded (E-214, E-196, E-220, E-189); new: the paper never mentions overlaps, and the shape remark.

---

## E-226 — n = 9 F-010 pair 3060000 vs 3304000: no key-kept J = 0 meet at depth 5 + 5 (REPEAT of E-219's NO); new YES controls on the 3304000 side only, at total <= 6
*2026-10-21* · **`timeout 10m .venv/bin/python -u -W ignore workshop/rounds/079/skeptic_f010join.py side x 3304000 5 540 <ckpt>`**, then `meet` on two checkpoints (full command list in `rounds/079/skeptic.md`, 160-320 s per side) · *workshop round 079, skeptic, refereed by toolsmith (minor revision, response done)*

Scope: n = 9, one inequivalent pair; E-212 `moves` (gate, J = 0 `tiltingPlus`, key kept), depth <= 5 per side; meets up to isomorphism. 3060000-side control is E-219's 6000030 (total 9), not rerun. J != 0 steps are only rejected, never walked, so the test cannot probe the J = 0 premise. Controls share the move set with the test.
Result: 3060000's ball (6 354 algebras) meets none of the balls of 3304000 (4 046), 3004000 (6 804), 3024000 (1 987) or two 8-step walk ends (11 172, 5 220). 3304000 meets its `lnaMoves` orbit-mates 3004000 and 3024000 at total 2 (trivial distance) and the walk ends at total 4-6 (Hom-verified, iso meets); so power on the 3304000 side is demonstrated to distance <= 6 only. 2400230 vs 3304000 (6 + 8, no meet) stays unexplained: that F-047 lists them as separate orbits is an inference from naming, not a certificate. Read with E-219, not replacing it. "7 + 7 not needed" holds only for power at distance <= 6 on the 3304000 side. `3004000` already appears as a second-quipu root in earlier guard-level walks; the Hom-verified join inside the J = 0 move set is the new part.

---

## E-225 — H-020 H1 (floating rules) for widths 9..11: 54 rules pass `verifyMove` at every length w+1..14, 0 failures in 1 692 applications; length 15 partial (killed at the 10-minute limit), 0 failures in the part that ran
*2026-10-21* · **`for w in 9 10 11; do for L in 10 11 12 13 14; do [ $L -gt $w ] && timeout 9m .venv/bin/python workshop/rounds/079/maverick_wide.py $L $w | tail -1; done; done`** (cells L <= 13 under 80 s; L = 14: 280 / 239 / 202 s) · *workshop round 079, maverick, refereed by toolsmith (minor revision, response done)*

Scope: floating `VERIFIED_MOVES` only, widths 9, 10, 11 (18 rules each); every rule at every L with w < L <= 14. Anchored rules, lengths >= 16, the L = 15 remainder and engine independence not covered (same `verifyMove` code as E-159, E-165, E-188, E-207); widths 4..8 not re-checked. New cells beyond E-165's w+1..w+2: w9 at 12..14, w10 at 13..14, w11 at 14. Weakest cell: w11 at L = 14, 90 applications over 18 rules.
Result: 0 failures; applications per cell (L = 14): 756 (w9), 252 (w10), 90 (w11). The referee reproduced every cell L <= 13 and w11 L = 14; the w9 and w10 L = 14 cells were not independently re-run. L = 15 partial counts (w9 660, w10 378, w11 224 applications, 0 failures) are not cells. No change to H-020's status.

---

## E-224 — n = 10: no shared `canonicalKey` between J = 0 F/R balls of radius 5 around 90000000 and radius 4 around 00000030 (MISS, a bound only; the pair is equivalent, E-190); same-machinery positive control HIT 5 of 5; n = 15 K0 = 5 scan sized: 24 shards fit under 10 min only with an n = 14 key table
*2026-10-21* · **`timeout 10m .venv/bin/python workshop/rounds/078/experimentalist_join10.py run 5 4 30000`** (6 m 49 s; control `experimentalist_join10_ctrl.py ctrl 1`; plan `experimentalist_shardplan15.py plan 400`) · *workshop round 078, experimentalist, refereed by theorist (minor revision, response done)*

Scope: n = 10, one pair; rounds/049 J = 0 F/R moves, not Hom-verified at n = 10; labelled `canonicalKey` (can hide an iso-level meet, E-164); cap 30 000 not reached; balls 18 776 and 3 870 keys, each holding only its own root of the 646 target-class algebras. Control walks are built from the same moves, so they test the join, not completeness of the move set. Ball growth x4.3 per level (about 50 CPU-min for 6 + 6, about 4 h per side for 7 + 7). Shard plan: key alone 3.8 min per shard of 24; with 15 deletion keys per row 62 min per shard, so Stage A (4 jobs, n = 14 key table) then Stage B (24 jobs, about 4 min each) then merge; key level only (E-173 scope), nothing of the scan run.

---

## E-223 — Does the Coxeter-key guard force D(i) acyclic? No (E-211 rerun); inside `mutationSearchDepthFirst` step 7 is applied only at nodes with no oriented cycle (search.py l. 420 `noCycles`), so E-199 covers the search; direct callers are unguarded
*2026-10-21* · **`.venv/bin/python -W ignore workshop/rounds/078/theorist_cycD_rerun.py`** (2 s) · *workshop round 078, theorist, refereed by scholar (minor revision, response done)*

Scope: one n = 4 monomial example (E-211, rerun) and a reading of search.py l. 362-470; unguarded call sites listed (mutation.py l. 41, 49, 105, 141; pathAlgebra.py l. 151; procedure.py l. 669, 671, 697), not analysed. Rediscovery of E-211 plus the one-line argument: the `noCycles` test is on the node mutated, and the only call in search.py is at l. 437 inside it. The guard's key is None on cyclic input and None is let through, so it never inspects D(i).

---

## E-222 — n = 7, key classes 1 and 2: the 8 E-216 chains (4 unjoined presentation classes, child and parent) have recorded F/R move lists, 32 edges, all Hom-verified (Hom(T,T[±1]) = 0, Hom dims = Cartan) with sign-aware isomorphism at every meet; child and parent end at the same seed in 3 of 4 reps; `mutateAtVertex` now refuses a cyclic D(i)
*2026-10-21* · **`for R in 0 1 2 3; do timeout 10m .venv/bin/python -W ignore workshop/rounds/078/toolsmith_chains.py $R 4 5; done`** (about 110 s for four) · *workshop round 078, toolsmith, refereed by skeptic (minor revision, response done)*

Scope: n = 7; one representative per E-213 presentation class (class 1 once, class 2 three times), child and parent = 8 algebras, not the 14 edges; target ball depth 4, algebra ball depth 5; generation of K^b(proj) by T assumed (E-168). Verifier = E-212 `horn` (power thin: 1 Hom rejection in 195 corruptions); a pass is Hom-consistent, not a proof.
Result: totals as E-216 (2, 2, 2, 3 / 6, 6, 5, 6); 8 of 8 chains verify, 0 fail. Seed ends (index in `classes[base]`): rep 0 child 1 / parent 1; rep 1 8 / 8; rep 2 child 1 / parent 8 (different seeds, link open); rep 3 1 / 1. Code: `procedure.mutateAtVertex` (and the left and multi-vertex callers) raises `CyclicDescendantsError` when D(i) has an oriented cycle or loop, `allowCyclic=True` restores the old behaviour; tests in `tests/test_cyclic_warning.py`; non-slow suite 1429 passed. Recorded scripts `rounds/073/theorist_cycD.py` and `rounds/065/theorist_g2cyclic.py` now pass `allowCyclic=True` (outputs byte-identical to the pre-guard code); 5 other direct-caller scripts needing arguments were not run. Consequence: E-216's "not Hom-verified" is now Hom-verified for its 8 chains; "25 of 25 / 70 edges joined" still rests on the J = 0 premise and the rep 2 seed link is open.

---

## E-221 — H-017 defect-1 control, n = 9, depth 5: 12 more members of four left-over LNAs return their source at depth 5 and not 4 (19 of 19 over 7 of 9 outside LNAs with E-203 and the referee's two runs); the controls test walk invertibility only
*2026-10-20* · **`LO=0 timeout 10m .venv/bin/python workshop/rounds/077/maverick_defect1_rest.py 9 5 5 1 2 4550400 --run`** (506 s; same for 5040330, 5050030, 5504030; `LO=1 ... 3505000 --run`, 383 s) · *workshop round 077, maverick, refereed by experimentalist (minor revision, response done)*

Scope: n = 9; monomial tree quipus from the forward walk (depth 5), cords >= 1, recorded path length 5, defect <= 1, Coxeter guard on; 12 of 33 listed members run (first 1-3 per LNA, not random), plus the referee's 2 (5040330 idx 2, 3505000 idx 3; not re-run by the author); 4444400 has no member with cords >= 1 and 3033030 is the defect-2 E-185 control. Nothing at n >= 10, depth >= 6, defect <= 0; (3,4) cell thin (2 members).
Result: hit 12/12, neg_ok 12/12; 17/17 with E-203, 19/19 with the referee's. The controls can fail only through an invertibility bug: they add cell coverage, not detection power for a defect <= 0 member. Label: no counterexample at depth 5, n = 9. T6 recommended to park (no more breadth slots) at the round-080 ledger; a scheduling decision, not a finding.

---

## E-220 — J = 0 => derived equivalence of the child to the parent factors into three links (AI Thm 2.32(b), Rickard, repo step 7); the named gap is "repo steps 1-7 = End(T)" (proved for acyclic D(i), E-199); E-211 has J = 0 on the repo's side and still fails (monomial, three cases; arXiv:1504.02617v1 and 1009.3370v3 only)
*2026-10-20* · **`.venv/bin/python workshop/rounds/077/scholar_jcheck.py`** (under 1 s) · *workshop round 077, scholar, refereed by skeptic (minor revision, response done)*

Scope: v1 of 1504.02617 and v3 of 1009.3370 (sources/); monomial parents, three cases (E-211, A_3/rad^2 at v = 1 and 2). Mostly consolidation of E-214/E-217/E-211. Not done: module/composition conventions traced line by line; Rickard Thm 6.4 not re-read (kept "per the repo's note").
Result: (a) J_j = 0 for all j != v iff the Okuyama-Rickard mutation T at v is tilting (AI Thm 2.32(b), 2.50(c) vertex form), a citation for the abstract T; (b) tilting => End(T) derived equivalent (Rickard); (c) repo child = End(T) is the gap: End(T) = H_0(kM) (Oppermann Thm 1.1/7.5, Gamma_red = N, E-217), kM = repo child proved for acyclic D(i) (E-199). Prop. 7.6 (l. 1027) is not needed for H_0 or tilting-ness, only to identify kM with Gamma_red and read H_{>=1}. E-211: J_j = 0 (j = 2, 3, 4), T tilting, End(T) ~ parent, yet the repo's step 7 drops rbar.b.c: the failure is step 7, not J, not the literature. Caveat: by name Oppermann's "left" is AI's mu^+ while the repo's J is the mu^- criterion (2.50(c)); the printed A_3 example matches J's side, the dual count J^dual (1,0,0 / (1,0) / (0,1)) says not tilting in all three, so the side match rests on one example and is flagged, not proved.

---

## E-219 — n = 9, 3060000 vs 3304000 (F-010, same key, inequivalent): no meet at 5 + 5 or 6 + 6 under key-kept J = 0 F/R moves; the search joins equivalents on the 3060000 side only, the 3304000 control (F-047 naming) fails to 6 + 8; the J != 0 filter rejects 0.6% of candidates
*2026-10-20* · **`timeout 10m .venv/bin/python -W ignore workshop/rounds/077/skeptic_f010join.py side A 3060000 6 540 $D/ck_A.pkl`** (then `side B 3304000 6 540 ...`, `meet ...`; full command list in `workshop/rounds/077/skeptic.md`; resumable, several commands per ball) · *workshop round 077, skeptic, refereed by theorist (minor revision, response done)*

Scope: n = 9 only; moves = the E-212 `moves` (gate, J = 0, `tiltingPlus`, legality, key kept); meets up to isomorphism (WL hash then networkx iso); depth <= 6 per side (<= 8 for the 2400230 control); one random-walk control, two same-profile-orbit controls. The 3304000 / 2400230 equivalence is by F-047 naming only (not certified).
Result: balls 1, 13, 83, 386, 1 584, 6 354, 26 353 (3060000) and 1, 11, 64, 282, 1 088, 4 046, 15 401 (3304000); 0 WL-hash coincidences at 5 + 5 and 6 + 6, so no meet, as the inequivalence predicts. Power is one-sided: 3060000 joins its own 10-step walk end and its same-profile orbit 6000030 at 4 + 5 (Hom-verified, iso meets); 3304000 does not join 2400230 at 5 + 5, 6 + 7, 6 + 8 (move-set gap, chain longer than 14, or naming error: not separated). So a NO for a pair with an end in the 3304000 class has no demonstrated power. A NO shows no J = 0 key-kept chain of <= 6 + 6; it does not show inequivalence (Happel + F-010/F-047) and says nothing about longer chains. New count: J != 0 candidates are rejected in the balls (99 of 16 573 for 3060000, 69 of 10 564 for 3304000, 99 of 16 441 for 6000030, 0 of 2 965 for 2400230, expansions to depth 5), so the earlier phrase "no J != 0 step enters the balls" (E-175, E-204) needs its meaning checked: here they are rejected candidates, none walked. 7 + 7 (about 1 hour) not run.

---

## E-218 — n = 6..12, A_n = kA_n/rad^(n-1) vs B_n (one 3-arrow end relation): same Coxeter key, not joined by orbit + mirror moves (union-find n = 9, 10; forward orbits n = 6..8, 11, 12); equivalent only at n = 9, 10; vertex deletion maps the pair by a rule; corrects the E-210 strings (one zero too many)
*Title claim "equivalent only at n = 9, 10" retracted -> R-014 (workshop round 106).*
*2026-10-19* · **`timeout 10m .venv/bin/python workshop/rounds/075/experimentalist_join9.py`**, **`.../experimentalist_delpair.py`** (about 18 s and 16 s; output `workshop/rounds/075/experimentalist_delpair_out.txt`) · *workshop round 075, experimentalist, refereed by maverick (minor revision, answered)*

Scope: the one family above, n = 6..12 (n = 5 listed). Equivalence of A_n and B_n is known only at n = 9 (round-065 cache, class P^(6)_(1,1), read through E-210's keys) and n = 10 (E-190); at the other n the pair is "same key, not joined". Joined/not joined is a statement about the orbit + mirror moves (and the free move), not about derived equivalence; at n = 11, 12 only forward orbits were walked. Row convention: an n-vertex LNA has an n - 2 entry row. A_n has the single longest relation, so it has no move and "not joined" is nearly tautological; the content is the B_n side.
Result: (1) E-210's strings `80000000` / `00000300` carry one zero too many for n = 9; the n = 9 images of the E-190 pair are `8000000` and `0000030` (same class, NOT joined: orbit of `0000030` is 144 rows, mirror-closed, not containing `8000000` or its mirror; union-find over all 1430 rows keeps them apart). The literal E-210 strings are a different n = 10 pair, which IS joined (orbit 1121 rows). (2) Deletion: every deletion of A_n is A_{n-1}; deleting i <= n-3 from B_n gives B_{n-1}, i >= n-2 gives the hereditary row `0..02` (other key). (3) |orbit(B_n)| = n 2^(n-5) for n = 6..12 (12, 28, 64, 144, 320, 704, 1536): a fit to 7 lengths, unproved; hereditary image orbit 2^(n-3) in the source n. Not claimed: B_n ~ A_n for other n, anything about H-020 head/tail (no cores), other relation placements (untested). Consequence: the pair 90000000 ~ 00000030 stays an equivalent pair not joined by orbit + mirror at n = 9 as well as n = 10, so it is a usable long-path control for the n = 10 join search (E-190).

---

## E-217 — Gamma_red = N (arXiv:1504.02617v1): a dg-algebra isomorphism Theta: N -> Gamma_red by hand, relative to the printed presentation of Gamma and d^2 = 0 on M; acyclicity of D(i) and J = 0 not used; one X-nonempty hand example and a dimension-only script; no machine check of Theta or d
*2026-10-19* · hand proof in `workshop/rounds/075/theorist.md`; **`.venv/bin/python workshop/rounds/075/theorist_thetadims.py`** (dimensions only, output `theorist_thetadims_out.txt`) · *workshop round 075, theorist, refereed by scholar (minor revision, answered)*

Scope: v1 of arXiv:1504.02617 only. Inputs taken as printed, not re-derived: the presentation of Gamma (l. 905-915; weak step W1), hat p hat q = hat(hat p q) (W2), Lemma 7.4 / Constr. 7.3, and d^2 = 0 on M (E-202 is numerical). Hypotheses used: Thm 1.1's only (non-negative grading, no degree-0 loop at i). Checked: the hand proof (Steps 1-5, letters of every type), the hand example A_3/rad^2, i = 1 (X non-empty: N and Gamma_red both dim 6, all degree 0, rho killed, d agrees), and a dimension count of normal V-words against hat p per (source, target, degree) on 8 small acyclic cases (equal in all 8; same construction on both sides, so a bookkeeping check, not independent evidence).
Result: closes the Gamma_red = N link left open in E-214, so End(T) = H_0(Gamma) = H_0(Gamma_red) = H_0(N) = H_0(kM) rests on Thm 7.5, the printed presentation of Gamma and the steps above. It does NOT say T is tilting and does not separate E-211 from E-199. Side finding (hand): A_3/rad^2 at i = 2 gives H_0(kM) = k[3 -> 2] x k with H_1(kM) != 0, a silting non-tilting mutation (X empty there). Open: a random-parent machine check of Theta and H_0 (needs explicit projective complexes); W1, W2; H_1(kM) and J.

---

## E-216 — n = 7, key classes 1 and 2: the printed representatives of the 4 unjoined presentation classes of E-213, and their parents, are joined to an LNA by J = 0 F/R `tiltingPlus` paths of total <= 6 when met up to isomorphism (tiltingPlus level, not Hom-verified; parent and child may reach different seeds); a labelled-`canonicalKey` search missed the class-1 child at 6 + 5
*2026-10-19* · **`timeout 10m .venv/bin/python -W ignore workshop/rounds/075/toolsmith_isojoin.py R 4 5 400000 500`** (R = 0..3, 60-90 s each) and **`toolsmith_join.py R 5 6 400000 DIR`** (5-10 min each); outputs `toolsmith_isojoin_r*_out.txt`, `toolsmith_join_r*_out.txt` · *workshop round 075, toolsmith, refereed by skeptic (minor revision, answered)*

Scope: n = 7; one representative per class (class 1 once, class 2 three times), child and parent: 8 algebras, not the 14 edges; J = 0 premise (edges are gate + `tiltingPlus` + key-kept F/R moves, not re-verified by the Hom test of E-212); iso meets with a complete target ball to depth 4; move lists not recorded (depths only); generation assumed (E-168).
Result: iso-meet totals (algebra side + target side): children 2, 2, 2, 3; parents 6, 6, 5, 6; upper bounds on the first meeting level. The labelled search (target ball depth 5, algebra ball depth 6, cap 400 000 not reached, single run) found the 3 class-2 reps but missed the class-1 child at 6 + 5: it is a vertex-relabelled copy of a node two steps from a seed, so the miss is the E-164 relabelling effect. Consequence for E-213: the 4 unjoined classes are joined to an LNA under the J = 0 premise, i.e. the J = 0 join covers the 70 key-kept failing edges up to relabelled copies, by representatives, for the child. It says nothing about parent ~ child (the seed-to-seed link is missing) and nothing about the premise itself. Open: record the move lists and run them through the E-212 verifier; the seed-to-seed link; rerun E-157's record-6 miss with iso meets.

---

## E-215 — Staged Cartan-congruence test (definite stage only): the n = 10 control 90000000 ~ 00000030 gets an explicit M-equivariant isometry P, 575 of 575 definite periodic n = 10 members pass against their group representative, 15 of 15 members of the n = 11 15-group pass on the two definite pieces (ranks 3, 2); NO power beyond signature not demonstrated; indefinite rank-6 piece and glue not run (idea level)
*2026-10-19* · **`.venv/bin/python workshop/rounds/074/maverick_isometry.py`**, `maverick_survey10.py`, `maverick_pieces15.py`, `maverick_controls.py` (whole controls run 63 s) · *workshop round 074, maverick, refereed by toolsmith (minor revision, answered)*

Scope: n = 10 definite LNAs with periodic Phi (577 definite; groups of 256 and 321; 575 = 320 + 255 members tested against their group rep) and the n = 11 15-group, definite pieces only. Convention (code): P C_a P^T = C_b, checked directly on all 575 n = 10 YES results (the reversed form P^T C_b P = C_a fails in all 575). A derived equivalence forces such a P, so a NO on the full lattice or on a canonical Phi-invariant piece would prove inequivalence; a YES only says "not separated" and says nothing about the glue between pieces. Power: the NO branch was shown only on an artificial non-Cartan (G, -M) pair (NO after 180 nodes); a real control (definite Cartan data of equal key and det, n = 4..9: 3, 12, 38, 112, 259, 271 pairs) gives all YES, no NO, so there is no pair in that range for the test to separate. Stage 2 (the rank-6 indefinite piece as a rank-1 hermitian lattice over Z[zeta_7]) is from memory, UNVERIFIED, not citable. Consequence for T3/T8: Cartan-level congruence of the n = 10 control and the definite pieces of the n = 11 15-group is consistent with, not evidence for, one derived class.

---

## E-214 — arXiv:1504.02617v1: Prop. 7.6 is stated under Thm 1.1's hypotheses only (no acyclicity), so it does not exclude E-211; End(T) = H_0(N) = H_0(kM) holds given Thm 7.5 and the unchecked identification Gamma_red = N, without 7.6; H_1 does use 7.6, whose printed proof is a sketch
*2026-10-19* · reading of `research/literature/sources/1504.02617v1-oppermann-quivers-silting-mutation.tex` (sha256 prefix 7cdf284fbc3dcd97); no script · *workshop round 074, scholar, refereed by skeptic (minor revision, answered)*

Scope: v1 only (journal version not seen, UNVERIFIED). Matched: Thm 1.1 (l. 263; no degree-0 loop at i, l. 264), Setup l. 283, Constr. 2.2 (l. 291), Def. 3.2 (l. 383), Constr. 7.3 (l. 958), Lemma 7.4 (l. 963), Thm 7.5 (l. 991), Prop. 7.6 (l. 1027, proof l. 1034-1042, two sentences; the sign arithmetic of both relations is correct). Hypotheses in force are exactly non-negative grading, free on degree-wise finite generators, no degree-0 loop at i: nothing on cycles, finite dimension, J or parallel arrows. So they cover acyclic D(i) and do not exclude the E-211 cyclic example, whose failure is the repo's vertex-simple step 7 (consistent with E-199's scope; E-189, E-211). End(T) = H_0(kM) needs no cancellation (J_0 lies in d(kM_1)); only H_1 and higher use 7.6. Hand check on the A_3/rad^2 example (l. 403-436): omega phi^* = psi, agreeing with 7.6. Open: the dg step of the cancellation (the leading words phi alpha^* and (alpha phi) beta^* never overlap is the missing lemma), Gamma_red = N, that Constr. 2.2 is degree-wise finite for E-211 (asserted, not shown), Sect. 8 (E-202).

---

## E-213 — n = 7, key classes 1 and 2, parent depth <= 8: the 70 key-kept `tiltingPlus`-false edges (E-204) have 60 distinct `canonicalKey`s but 12 distinct children up to vertex and arrow relabelling; 4 of the 12 (14 edges, all parents at depth 8) contain no E-151 window child and are in no recorded J = 0 join
*2026-10-19* · **`timeout 10m .venv/bin/python -W ignore workshop/rounds/074/skeptic_failkids.py 7 C 9 590 S/4 DIR/cC_sS.pkl`** then `skeptic_failkids_an.py DIR`, `skeptic_ctrl.py DIR`, `skeptic_failkids_hand.py DIR` (see the submission for the sharding) · *workshop round 074, skeptic, refereed by theorist (minor revision, answered)*

Scope: n = 7, key classes 1 and 2, parent depth <= 8 (complete, no shard budget-stopped); children compared as presentations (quiver with relations, signs up to arrow rescaling), not as derived classes; "joined" is under the J = 0 premise (E-157/E-160/E-163/E-212). Counts: 34 + 36 = 70 edges as E-204; 60 keys (24 + 36); 12 iso classes (7 + 5, sizes 16, 10, 10, 6, 6, 6, 4, 4, 2, 2, 2, 2); the 25 E-151 window children (positional reconstruction reproduces E-157's 16 + 9) fall into 8 classes; 4 classes (14 edges) contain none and none is the opposite algebra of any of the 12 (0 matches). Controls: 66 of 66 random relabellings recognised, 13 equal-size class pairs separated. Class 1 window membership rests on positional reconstruction and count agreement (`toolsmith_collect.py` for class 1 exceeds 10 min); the theorist re-ran the analysis on the pickles byte-identically but not the BFS. Hand-checked child (class 2, v = 6): Hom(T,T[-1]) = 1-dimensional at (3,6), Coxeter polynomials equal. Consequence for T10: "25 of 25 joined" covers 8 of 12 presentation classes of the 70; the other 4 have no recorded join, J = 0 or otherwise (their derived relation to their parents is open).

---

## E-212 — n = 7 class 2, 8 of the 9 E-151 key-kept J != 0 steps (rebuilt at 20 000 expansions): parent and child joined by Hom-verified F/R tilting chains with isomorphism (not the labelled `canonicalKey`) at the meets; record 6 undecided, class 1 not run; the NO power of the verifier is thin (1 Hom rejection in 195 corruptions, no key-equal inequivalent control at n = 7, n = 9 F-010 4 + 4 no meet)
*2026-10-18* · **`timeout 10m .venv/bin/python -W ignore workshop/rounds/049/toolsmith_collect.py 7 2 20000 /tmp/ts73/c2.pkl 100`** (311 s) then **`.venv/bin/python -W ignore workshop/rounds/073/toolsmith_certificate.py /tmp/ts73/c2.pkl 2 4 chain`** (idx 0..8, < 1 s each; modes `corrupt`, `seedlinkiso`, `f010` as in the submission), `toolsmith_keymoving.py`, `toolsmith_f010inv.py`; outputs `toolsmith_*_out.txt`, `toolsmith_f010_d4.txt` · *workshop round 073, toolsmith, refereed by skeptic (minor revision, answered)*

Scope: n = 7, key class 2 only, the 9 failing steps of E-151 rebuilt (not the 36 class-2 edges of E-204); generation of K^b(proj) by T assumed (E-168); chains are the printed E-157 style paths. An edge passes iff Hom(T,T[-1]) = Hom(T,T[1]) = 0 and dim Hom(T_i,T_j) = Cartan of the child (`skeptic_tilt.py`, no `tiltingPlus`, gate or key); a meeting passes iff an explicit graph isomorphism of the structure graph exists (arrow identity inside relation terms collapsed: a necessary test; `parallel-at-meet` False at every meet printed). Records 0-5, 7, 8: YES, 15-18 edges per side with seeds equal, isomorphic (04000 and its relation dual are one algebra) or joined by a short Hom-verified chain (record 7: 5 edges, seeds 9 ~ 11; record 8: 2 edges, seeds 7 ~ 0); skeptic re-ran all eight. Record 6: no child path (E-157 miss), undecided. Hom(T,T[-1]) = 1 for the failing T at all 8, so these steps land in the parent's class despite J != 0 at that T (under the generation assumption).
Power of the NO: 195 of 195 single-edge corruptions of record 4 rejected, but 125 are "no legal step", 70 non-isomorphic meet, 1 Hom failure; key-moving children rejected (forced by the Coxeter key); key-kept `tiltingPlus`-true children accepted, 0 disagreements over about 150k verdicts per the shards. No key-equal inequivalent pair exists at n = 7; n = 9 F-010 pair 3060000 vs 3304000: no meet at depth 4 + 4 (116 s; balls 1584, 1088), a bound only; YES control meets at 5 edges (55 s) and at 5 + 5 (507 s); the 5 + 5 NO control hit the 10-minute cap. Cartan invariants (det, SNF of C, C+C^T, C-C^T, signature, Coxeter polynomial) are all equal for the F-010 pair, so a Cartan-only certificate cannot say NO there. New content over E-157/E-161/E-163: the seed-to-seed link (parent and child can reach different seeds; E-157 did not say which) and isomorphism at the meets; `canonicalKey` separates isomorphic seed pairs (10,11), (8,9), (2,3), (4,7), (5,6), (1,12) of class 2 (the E-164 point seen on the seeds).

---

## E-211 — The Coxeter-key guard does not force D(i) acyclic (the search's whole-quiver `noCycles` test does); for at least one finite-global-dimension cyclic parent (n = 4, monomial, one vertex) the repo's step 7 omits a relation and the child is not derived equivalent, so E-199's "repo kernel = Oppermann kernel" fails when D(i) meets a cycle
*2026-10-18* · **`.venv/bin/python -W ignore workshop/rounds/073/theorist_cycD.py`** (2 s) · *workshop round 073, theorist, refereed by scholar (minor revision, answered)*

Scope: one explicit counterexample (arrows a:1->2, s:2->3, b:3->4, c:4->3; relations as, sbc, cb; mutated at i = 1; gd <= 4 from the projective resolutions of S1..S4), plus a reading of `search.py`; not a classification of which cyclic D(i) fail, no sweep (the repo's path enumeration is vertex-simple). Reading: `coxeterGuard` returns None keys on cyclic quivers and a None key is let through (l. 461-468), the guard is off for a cyclic start (l. 362-367); what keeps every parent acyclic in `mutationSearchDepthFirst` is `noCycles = not simple_cycles(baseQuiver)` and `if depth > 0 and noCycles` (l. 377, 420), a test on the whole parent, so with or without the guard the E-199 open case (a cycle meeting D(i)) is vacuous there, which accounts for E-204's 0 cyclic parents. Counterexample: the gate admits i = 1; step 7 offers only vertex-simple tails, so rbar.b.c (b c goes round the cycle 3 <-> 4) is dropped; the repo child's true Coxeter polynomial is x^4+x^3+x^2+x+1, the parent's is (x+1)^2(x^2+1); a source tilt preserves the Coxeter polynomial of a finite-gd algebra, so the repo child is not derived equivalent (the failure rests on this alone; the corrected child with rbar b c = 0 has the parent's polynomial but is not used in the argument). E-199(B) itself (K = {z_0 : (d z_0)/a in I}, true paths) is untouched. Not claimed: that any such step occurs in a search walk (it cannot), that E-157/E-160/E-163 are affected (E-198: acyclic parents), or anything on direct callers of `mutateAtVertex` (no `noCycles` test there; E-198 scanned the printed paths only). `CyclicQuiverWarning` is emitted but nothing refuses.

---

## E-210 — S-1, n = 10 -> 9: the E-190 pair 90000000 / 00000030 is outside the D >= 3 free-stretch rule's domain (90000000 has D = 0 at every vertex); all 10 deletions of 90000000 and i = 1..7 of 00000030 land in the exact n = 9 class P^(6)_(1,1), i = 8..10 in the hereditary class P^(0)_(0,8); exact `classifyLength(10)` sized (seed 2 967 of 4 862 rows, 311 s), not run
*2026-10-18* · **`.venv/bin/python workshop/rounds/073/experimentalist_pair.py`** (2 s); size: `timeout 10m .venv/bin/python workshop/rounds/073/experimentalist_plan10.py --samples 6 --sample-seconds 60` (about 5.5 min) · *workshop round 073, experimentalist, refereed by maverick (minor revision, answered)*

Scope: one pair, all 10 deletions each; n = 9 labels exact (classifyLength(9) cache, 1430 rows); image classes compared by label only (not shown to be one n = 9 object by orbit + mirror; open). `removeVertex` contracts through the deleted vertex (i = 7 of 00000030 gives 00000300). 90000000 is degenerate (every deletion of a rad^9 algebra is rad^8), and "7 of 10 deletions of 00000030 share the class" is 00000030's own behaviour, not evidence for a transport rule. Images: 90000000 -> 80000000; 00000030 -> 00000300 (i = 1..7), 0000002 (i = 8..10, D = 0). Its D >= 3 cells (i = 1..4) land in P^(6)_(1,1), the class of 90000000's images. Size of exact n = 10 labels: 1 895 unplaced rows searched at 0.9 to 5.7 s (6 samples; 3 h is arithmetic, not a bound); `resolveMergeCandidates` unsized (E-032: 1 010 rows in 9 h on the old engine). Resume loop around `experimentalist_plan10.py --run` (exit 2 on budget, 124 resumes, worst case 57 h); exit-2 path checked at n = 8 by the referee (four consecutive stops, unplaced 10, 8, 7, 5). Not approved for OVERNIGHT.md (chair's decision, round 073).

---

## E-209 — n = 11, all four periodic groups (535, 64, 24, 15): SNF(xC+C^T) (x = -5..5), Z-conjugacy of Phi (15-group only, 14 of 14 pairs) and (rank, signature, det, theta<=8) of the pieces ker f(Phi^T) are constant in each group; Candidate C is not decided; the 16 unplaced LNAs of E-162 lie in none of the four groups (idea level)
*2026-10-17* · **`.venv/bin/python workshop/rounds/071/maverick_snfx.py`**, `maverick_conj.py`, `maverick_pieces.py`, `maverick_orbits.py`, `maverick_place16.py`; n = 10 control `timeout 10m .venv/bin/python workshop/rounds/071/maverick_control10.py 10 8` (143 s); outputs `*.out` in the round directory · *workshop round 071, maverick, refereed by skeptic (minor revision, answered)*

Scope: n = 11 only; Cartan-level probes. A NO would have been two members of one group differing on any probe; none occurred, so the outcome is a null. Power is not established: no known inequivalent n = 11 pair shares key, signature and these invariants. At n = 10 the control (indefinite filter dropped) gives identical piece tuples to the known-equivalent pairs 90000000 ~ 00000030 and 34504030 ~ 50505000 and separates D_10 from 50505000, which signature already separates, so the invariant is not blind but adds no power beyond signature. Pieces are compared by (rank, signature, det) where indefinite, with theta<=8 where definite: a necessary invariant of the isometry class, not the class. Z-conjugacy of Phi in the 15-group (explicit P in GL_11(Z), exact) implies the SNF scan there; the scan adds content only for the other three groups. The 15-group has 9 orbit+mirror classes (24-group 10, 64-group 25, 535-group 213): a lower bound on derived classes under known moves, not a count. The 16 unplaced LNAs differ in Coxeter key and signature ((9,1,1) against (9,2,0)); their Phi is not periodic within the order cap 200 (cap-limited, not a proof). Overlaps E-197 (constant per-factor SNF and q_G; it listed SNF(xC+C^T) and Z[Phi]-isometry as not run) and E-066 (orbit+mirror refines the key). The full isometry question (an explicit P with P^T G_b P = G_a) is not decided. H-017/T3 statuses unchanged.

---

## E-208 — arXiv:2112.08129 (e-print v2) states steps 1-7 and no LNA rule; E-187/E-205 use steps 3-7 as printed (Sect. 6 example compared by eye); for a monomial parent the repo gate equals the hypothesis of Thm 4.3 under a derived (not printed) Hom description
*2026-10-17* · **`.venv/bin/python workshop/rounds/071/scholar_paper_example.py 8`** (under 5 s); `grep -n -i "nakayama\|LNA\|Catalan"` on the unpacked LaTeX gives no hits · *workshop round 071, scholar, refereed by theorist (minor revision, answered)*

Scope: the LaTeX of the e-print (sha256 of the .src d5b2f668...6c6d; arXiv lists v1 and v2, the e-print is the current one, byte-identity with the v2 PDF UNVERIFIED). Theorem numbers counted from `\newtheorem` (theorem, lemma, observation and remark share one counter per section; Sect. 4: lemma 4.1, observation 4.2, Thm 4.3, Thm 4.4, lemma 4.5); the referee re-counted and re-checked the quoted statements and the two Sect. 6 step-number slips. The paper has no Nakayama, LNA, Catalan or relation-slide statement: the one-step rule of E-182/E-187/E-205 is the project's. Steps 3-7 as E-187 uses them agree with the printed text (Thm 3.1, Lemma 5.7, Note after step 7). Gate: for a monomial parent, with Hom(P_i*[1], Lambda) read as {g : g.[alpha] = 0} (derived, not printed), the repo gate is exactly the Thm 4.3 hypothesis; Thm 4.3 is one-way (Hom = 0 implies tilting), so necessity rests on Thm 4.4 plus that derivation. Slips in the paper: Thm 3.1 "i != 0"; Sect. 6 swaps steps 3 and 4 (l. 873, 880). Right mutation only; the left/right and op convention of Thm 3.1 against the repo's arrow direction is checked only through the worked example, not proved. Closes the "comparison with steps 3-7 (scholar)" item of E-187; the reduction step of E-187 (ideal = vanishing line paths) is not covered by the paper.

---

## E-207 — A second implementation of verifyMove's matching, application and Coxeter test reproduces all five E-188 cells (width/length 6/11, 7/10, 7/11, 8/11, 8/12): 8 248 applications, 0 failures, 0 skipped
*2026-10-17* · **`timeout 10m .venv/bin/python workshop/rounds/071/skeptic_verify.py LENGTH WIDTH`** (10 7 | 11 6 | 11 7 | 11 8 | 12 8; 13 to 84 s each; outputs `skeptic_verify_L_W.out`), controls `CONTROL=seq|after|samecount NOWRONG=1`, `skeptic_coxsep.py SEED` · *workshop round 071, skeptic, refereed by toolsmith (minor revision, answered)*

Scope: floating `VERIFIED_MOVES`, every rule at every window and every LNA of the five cells, no cap. Rewritten: LNA enumeration (equals `nakayama.allRelationLengths` as a set), window matching, rewrite application, admissibility check, and the Coxeter polynomial of the mutated LNA (own Cartan matrix). Shared with the package, so NOT independent: the mutation engine (`mutationIsPossibleAtVertex`, `quiverMutationAtVertices`), `lm.VERIFIED_MOVES`, `lm.anchorOf`, `lm.asRelLengths`, `lm._copy`, `lm._quiet`. Counts equal E-188's in every cell. Power controls at 7/10 (650 applications): wrong mutation sequence 560 failures (520 ILLEGAL, 40 WRONG); wrong claimed result 650 WRONG; Coxeter-only (a different LNA with the same relation count substituted, WRONG check off) 400 COX, the other 250 have equal polynomials; Coxeter separates 274 and 279 of 300 random length-10 pairs (seeds 0, 1). Confirms E-188; H-020 status unchanged. Anchored rules, widths 9..11, lengths above 13 and engine-level independence remain open, so a proposal to close T4 would need those named.

---

## E-206 — n = 10 -> 9, 4 686 of 4 862 LNAs (key + orbit labels, 176 unresolved dropped): deleting a vertex at distance D >= 3 from every relation gives one n = 9 class for 10 of 10 labels that have such a cell (382 cells; three labels rest on 6 or fewer cells); 32 of 42 labels have no such vertex; D >= 2 fails for 2 of 19 labels, both inside one exact class; rediscovery of E-114/E-146, the n = 10 analogue of E-200
*2026-10-17* · **`.venv/bin/python workshop/rounds/070/experimentalist_free10.py`** (10 s), **`experimentalist_free10_d2.py`** (12 s), **`timeout 10m .venv/bin/python workshop/rounds/070/experimentalist_pool.py`** (about 2 min) · *workshop round 070, experimentalist, refereed by scholar (minor revision, answered)*

Labels are Coxeter key + free/edge/double orbit + mirror, not exact `classifyLength` classes (a full n = 10 run takes hours: proposal in the submission); image classes are exact (round-065 cache). Pooling cannot hide a D >= 3 failure, but can manufacture D <= 2 failures; the 262-row D = 2 failing label is one exact class, and the 368-row component of the 680-row label fails by itself, so both D = 2 failures are real. The split is by vertex, not by the length of the nearest relation (16 vs 11 cells next to a 3-relation). New only: the D-cell table, the unfitted list (32 of 42), the single-class check. Not covered: orbit, verdict, head/tail; other rules for the 32 unfitted labels. Thread S-1.

## E-205 — Left mutation of an LNA row is the mirror of E-187's rule: gate passes iff v >= 2 and no relation starts at v-1; the result is an LNA iff v = 2 or (v-2, v) is a relation, which slides one place right; per-vertex count C_{v-2} C_{n-v}, total C_{n-1}; machine-checked on the repo's left mutation for every row and v, n = 4..10 (24 310 gated events at n = 10; n = 11 by the referee, 16 796 LNA results, 7 m 22 s); a reduction to E-187 via `_opposite`, relative to the repo's `procedure`, not the paper
*2026-10-17* · **`timeout 10m .venv/bin/python workshop/rounds/070/theorist_leftcheck.py 4 10`** (about 2 min; output `theorist_leftcheck.txt`, "violations: none") · *workshop round 070, theorist, refereed by experimentalist (minor revision, answered)*

Closes the "left mutation by duality" item of T7 (E-187, E-182). The mirror is the relation dual (F-025 / E-026 retraction), so the direct run against the repo's left mutation is the real check, not the coordinate map. "Not LNA" is checked only by a necessary condition (arrow count n-1 or n, a degree-2 vertex), not classified. Not covered: two bystanders, k >= 4, the comparison with arXiv:2112.08129 steps 3-7 (scholar), the n = 6 non-monomial observation.

## E-204 — n = 7 key-guarded balls, parent depth <= 8 (complete for classes 1, 2): 0 cyclic children in 277 669 key-kept edges (277 894 legal edges; the 225 difference is key-moving); n = 8 (class 0 depth 8, class 2 depth 7 and part of 8, budget-stopped): 0 in 71 605; the same balls hold 70 key-kept `tiltingPlus`-false edges (34 class 1, 36 class 2), where E-151/E-192 counted 25 at a capped level
*2026-10-17* · **`timeout 10m .venv/bin/python -W ignore workshop/rounds/070/toolsmith_cyccount.py 7 1 9 570 0/4`** (shards 0/4..3/4, about 411 s each; also class 2; n = 8: arguments `8 0 8 540`, `8 2 8 540`; sums in `toolsmith_cyccount_n7_sums.txt`) · *workshop round 070, toolsmith, refereed by skeptic (minor revision, answered)*

Cyclic parents whose cycle meets D(i): 0 here (no cycle at all, before or after `reducePathAlgebra`, for legal, illegal and key-moving children); E-199's condition is not used by any step of these balls. Cross-tally: 277 599 key-kept tilt-true, 70 key-kept FAIL, 0 key-moving tilt-true, 225 key-moving FAIL, so the 70 are the J != 0 steps that keep the key. The 70 are edges, not distinct children; E-192's 25 was a capped count, never claimed complete, so "25 of 25 joined under the J = 0 premise" (E-157, E-160, E-163) covers a subset of the failing children of these balls. An n = 7 inequivalent control is forced to say NO (every certified inequivalent n = 7 pair has different keys, a J = 0 step keeps the key); the live control is the n = 9 F-010 pair (3060000 vs 3304000): J = 0 depth 7 + 7, reach sets 10 526 and 5 625, 0 meetings (333 s); gate + key gives identical reach sets, so no J != 0 step enters and the control still cannot test the premise. The detector was injected with a cycle only on the non-key branch (referee); the key-preserving injection is open. Depth 8 + 8 is about 16 min per mode (proposal).

## E-203 — n = 9, depth 5: the defect-1 source control E-185 left open passes, 5 of 5 members run (LNA 3345000 x3 cells (2,3), (2,3), (1,2); 3455000 x1 (2,3), referee's run; 3505000 x1 (3,4), a 3-cord member), each returns its source at depth 5 and at 0 of 5 at depth 4; six more LNAs sized only; this is completeness on forward-reached members, not detection of a defect <= 0 member
*2026-10-16* · **`timeout 10m .venv/bin/python workshop/rounds/069/maverick_defect1.py 9 5 5 1 3 3345000 --run`** (517 s; members listed in `maverick_defect1_members_*.txt`; 3455000 member 274 s, 3505000 member 187 s) · *workshop round 069, maverick, refereed by experimentalist*

Members: monomial tree quipus from the forward walk, cords >= 1, recorded path length exactly 5 (shortest recorded path only), Coxeter guard `coxeterGuard=True` (the default of `search.mutationSearchDepthFirst`). Other LNAs (4550400, 5040330, 5050030, 5504030, and the rest of 3505000) were sized, member back-searches not run; 4444400 has no defect <= 1 member within depth 5. H-017 stays OPEN; the thread may park as search-only, refutation-only (proposal for the next ledger).

## E-202 — Oppermann arXiv:1504.02617v1 Sect. 8: the Lemma 8.2 sign (l. 1058) is correct, the proof's last line (l. 1105) is mis-simplified; d(alpha) = 0 holds by the non-negative grading; Sect. 8 uses only that grading plus "arrows of A are degree 0 and not loops"; an executable d^2 test of Def. 3.2 passes on 7 082 random M-letters (degrees <= 2) with the printed signs (control sign: 788 failures) and the Lemma on 610 random (p, alpha) pairs (control: 280 disagreements)
*2026-10-16* · **`.venv/bin/python workshop/rounds/069/scholar_oppermann_sign.py 200`**, **`scholar_oppermann_lemma.py`** (under 1 s each) · *workshop round 069, scholar, refereed by skeptic (minor revision, answered)*

Resolves the two points E-196 left open. Both scripts share one M-degree function `M.deg`, hand-checked against the .tex (l. 332, 342, 351, 358), so they test the signs under that reading of ||.||; seeds `random.Random(0)` and 1; instances have non-negatively graded free dg quivers with degrees <= 2. The citation for A is l. 321. Not covered: degree >= 3, the journal version (UNVERIFIED), Prop. 7.6 (cancellation, a sketch) and the quasi-isomorphism of Sect. 7, so J = 0 is not implied. The open case stays a cycle meeting D(i).

## E-201 — n = 7, key class 1: one rebuilt key-guarded BFS reproduces E-147's counts (67 J != 0 steps, 13 with D = 0, 12 strict H1/H2) at one window of 22 450 to 24 032 expansions; its first 13 D = 0 steps all fail `tiltingPlus` (under the J = 0 premise), 10 lie in E-151's 16 and 3 beyond its 20 000-expansion cap; 5 of the 13 have a parent with parallel arrows; the counts 13, 16, 9 grow with the cap (111 key-keeping failing pairs at 45 000 expansions)
*2026-10-16* · **`timeout 10m .venv/bin/python -u workshop/rounds/069/skeptic_c1_13.py 1 500 45000`** (resumable, run 3 times, about 27 min in all, checkpoint in /tmp, 71 MB, not committed; last call prints the analysis), **`skeptic_c1_13_rebuild.py`** (20 s), **`skeptic_c1_13_prefix.py`**, **`skeptic_c1_13_h1h2.py`** · *workshop round 069, skeptic, refereed by theorist*

Identity with E-147 is by count agreement at one window of one deterministic walk (E-147 kept no step list), not step for step; the referee re-ran the post-processing from the author's checkpoint, not the 27-minute walk. First 13 D = 0 steps: all gate-admitted, all fail `tiltingPlus`, all keep the key, all have dim Hom(T,T[-1]) != 0 (independent Hom test, Ladkani restated); first seen at expansions 7 369 to 22 450; steps 1 to 10 are exactly E-151's 16 (parent, v) pairs collapsed by Cartan class; steps 11 to 13 lie beyond E-151's cap, which explains E-179's "E-147's 13 not reproduced inside the 16" (a cap artefact, not a discrepancy). 8 of the 13 parents were rebuilt by hand from arrows and relations (gate, `tiltingPlus`, key, child agree); the 5 with parallel arrows (steps 1, 2, 7, 8, 9) cannot be, and rest on the in-process walk plus the Hom test. E-147's own `shape`/`strict` functions give 12 strict H1/H2 among the 13. Cap dependence: distinct J != 0 Cartan steps 2, 4, 11, 47, 64, 359 at 2.5k, 5k, 10k, 15k, 20k, 45k expansions; all 111 key-keeping pairs at 45 000 fail `tiltingPlus` and Hom(T,T[-1]) != 0 (dim 1, 2, 3 in 94, 14, 3). Not tested: whether any child is derived equivalent to its parent (the J = 0 premise); class 2 not rerun. The remark |supp J| = 1 in 12 of 13 is an observation at one sample.

## E-200 — n = 9 -> 8, all 1430 rows (20 -> 11 derived classes): the image class of a vertex deletion is not fixed by source class, deleted position i or left/right relation coverage (62.6% leave-one-out against 57.6% for the class alone); only E-114's free-stretch rule works (distance d >= 3 from every relation support: 6 of 6 classes, but two of them on 4 and 2 cells); the Coxeter key changes exactly when the class does at this size; orbit, verdict and head/tail were not tested (none exist at n = 9)
*2026-10-15* · **`.venv/bin/python workshop/rounds/067/experimentalist_deltable.py`**, **`experimentalist_delsplit.py`** (13-16 s each; need the round-065 class CSVs) · *workshop round 067, experimentalist, refereed by theorist*

The 20 x 11 table of image classes per i is in `workshop/rounds/067/experimentalist_deltable_n9.txt`. Histograms are symmetric under i <-> 10 - i; four classes have a single image per i, the others 2-6. Determinism of image class from (class, i, coverage): 66.5% in sample, 62.6% leave-one-out (63.1% with class fallback), 57.6% for the class alone; the gain is 5 points. Free-stretch: d >= 3 cells 127 (per class 61, 26, 24, 10, 4, 2), one image class in 6 of 6 classes, 797 of 797 same-class pairs agree; d >= 2 fails in `P^(4)_(1,3)`; d >= 1 gives one image class for 8 of 16. Largely a recount of E-114 / E-146 / E-194 with exact `classifyLength` labels; new only as the explicit table and the key = class remark at n = 8 (E-146 / E-173 separate key from class at n >= 12). Only four group-by predictors were tried; other rules were not searched. Item 2 for orbit / verdict / head-tail needs n >= 12 (not feasible here); S-1 stays open there.

## E-199 — g = gd and Lemma L hold for true paths with no acyclicity assumption (proof); the repo's step-7 kernel equals Oppermann's red(Z_1 e_i) whenever the vertices reachable from i form an acyclic set D(i); 7 389 random pairs with an oriented 2-cycle upstream of D(i), 0 differences (the test checks the code only, by the proof the cycle is invisible to step 7)
*2026-10-15* · **`timeout 10m .venv/bin/python -W ignore workshop/rounds/067/theorist_cycup.py 12 250`** (48 s, last line `ALL EQUAL, g = gd`); `theorist_cycoff.py 12 300` (3 s, low power: 1 pair with K != 0) · *workshop round 067, theorist, refereed by skeptic*

(A) g(v) = gd(v) for every quiver and relation set (a cycle with zero reduction splits by first arrow, so it lies in rad Z_1; reduction is injective on the generator quotient). (B) red(B_1 e_i) = rbar . I and K = {z_0 : (d z_0)/a in I for every arrow a out of i}; E-193's restriction of Lemma L ("no path from t(r) returns to i") came from vertex-simple paths, not from the mathematics. (C) Step 7 only sees D(i), so the E-193 condition shrinks from "parent has no oriented cycle" to "no oriented cycle meets D(i)". The skeptic checked the proofs (A), (B), (C) line by line and re-ran `theorist_cycup.py` (48 s, 7 389 pairs, 0 differences); 'on' count is 5 840 (typo 6 080 corrected); `thruI` = 1 692. Does NOT prove J = 0: J lives in H_1(M), not only in the generators. Not covered: a cycle meeting D(i); `theorist_cycoff.py` has almost no power. The proofs are by hand (no machine check of (A)).

## E-198 — Every parent on the printed E-157/E-160/E-163/E-169 paths is acyclic: n = 7 (370 edges) is E-168 (not rerun), n = 10 (E-169 group-A merge, 5 paths, 35 parents, 5 ends) rescanned, 0 loops or oriented cycles; replayed ends isomorphic to the E-169 targets 5 of 5; injected-cycle control 4 of 5; `cartanMatrix`, `isInIdeal`, `_minimalGenerators` now emit `CyclicQuiverWarning` on cyclic input (values unchanged)
*2026-10-15* · **`.venv/bin/python workshop/rounds/067/toolsmith_cycscan.py`**, **`toolsmith_cycscan2.py`** (seconds); `.venv/bin/python -m pytest -q tests/test_cyclic_warning.py` (3 passed) · *workshop round 067, toolsmith, refereed by maverick*

The n = 7 half is a rediscovery of E-168; the n = 10 half (35 of 35 parents acyclic, 0 parallel) is new, with the ends compared by structure graph (quiver plus relation paths) to the LNAs of the `end relLengths` in `054/experimentalist_amerge_out.txt`: 5 of 5 isomorphic, 0 of 5 labelled-equal. Control: an arrow 10 -> 1 added to a copy of one parent per path makes the scan report cyclic on 4 of 5 (the fifth has no directed path 1 -> 10). Step 1 of each path is an LNA, so 35 of 35 is less than 35 independent trials. Not covered: cyclic children as later parents off the printed paths (E-193 seed 12), key-kept balls, n = 8, 9. Library change: `arrowPaths.py` (`CyclicQuiverWarning`, `hasOrientedCycle`, `warnIfCyclic`), `procedure.py`, `tests/test_cyclic_warning.py`; full `pytest -m "not slow"`: 1426 passed, 1 xfailed, 414 s. The warning never raises, so `-W error` runs fail on cyclic quivers.

## E-197 — n = 11, the four E-190 periodic groups (535, 64, 24, 15; 638 LNAs of 16 796): SNF of the symmetrised Euler form G, of Phi-I, Phi+I, f(Phi) per Coxeter factor, and the discriminant form q_G are constant inside each group, so these Cartan-level invariants cannot split it (also at n = 10, 2 groups); this does not show a group is one derived class, and invariants such as SNF(xC + C^T) or the Z[Phi]-isometry class were not run
*2026-10-15* · **`timeout 10m .venv/bin/python workshop/rounds/066/maverick_finer.py 11`**, **`maverick_factors.py 11`**, **`maverick_qform.py 11`** (27-29 s each; `10` also) · *workshop round 066, maverick, refereed by experimentalist*

One SNF tuple and one q_G per group (det G = 2, 4, 8, 8; SNF(G) = (2), (4), (8), (2,2,2)); signature (9,2) in every member; n = 10 has a second group (1 member, ord Phi 84, det G 7) also with one q_G. Precedent E-154 (n = 7: an explicit integral P between Cartan matrices in a key class) is stronger and is not reproduced; F-047 (Z-conjugacy of Phi) is finer than the per-factor SNF and not computed here. A uniqueness-in-genus step (Nikulin Thm 1.13.3, stated from memory, UNVERIFIED) would make G pairwise Z-congruent inside each group, which is Cartan-lattice level only. T3/T8: Candidate C is not decided at n = 11 by these invariants; E-190 stands.

## E-196 — Oppermann arXiv:1504.02617 has only v1 on arXiv (v2, v3 return 404; e-print sha256 prefix 7cdf284fbc3dcd97 = our source); Thm 1.1 and Sect. 7-8 state and visibly use no hypothesis on cycles, J or finiteness beyond degree-wise finiteness and no degree-0 loop at i; the cancellation step (Prop. 7.6) is a sketch, and two possible gaps in Sect. 8 are noted, none checked
*2026-10-15* · reading, no script; sources: `research/literature/sources/1504.02617v1-oppermann-quivers-silting-mutation.tex`, arXiv API and abs/e-print for v1..v3 · *workshop round 066, scholar, refereed by toolsmith*

Extends E-189 (Thm 1.1 hypotheses, cancellation a sketch); new here: the version check (journal version not fetched, UNVERIFIED), the numbering of Sect. 7-8 matched by hand (Def. 3.2 l. 383, Thm 3.3 l. 397, Thm 7.5 l. 991, Prop. 7.6 l. 1027, Sect. 8 Thm l. 1048, Lemma 8.2 l. 1055, Prop. 8.3 l. 1109), and Sect. 8 l. 1048-1144 read in full (signs not re-derived). Observations, unresolved: the sign at the end of the Lemma 8.2 proof (l. 1105) does not visibly agree with its statement (l. 1058); l. 1124/1140 seem to need d(alpha) = 0 or in the span of paths starting in A; the degree argument for triangularity of the cancellation is checked only for the term partial(phi) alpha^-1, not for the Delta-expanded terms (the ordering is heuristic). Claim is about hypotheses stated or visibly used, not the truth of Sect. 8. Bears on H-015 (J = 0 premise; no new test).

## E-195 — The uniform transpose of E-181 is the `cartanMatrix` indexing, not a misreading: Cartan(child) = H^T at 2 146 of 2 146 LNA and dual steps n = 4..7 (no gate; J = 0 and J != 0), and `mutateLeftAtVertex` agrees with the covariant construction on the opposite algebra (Cartan = H, 2 146 of 2 146); identification with Oppermann's left/right by hand on A3/rad^2 only, so the left/right item stays open
*2026-10-15* · **`timeout 10m .venv/bin/python workshop/rounds/066/skeptic_side.py 4 5 6 7`** (13 s; output `skeptic_side.out`) and **`.venv/bin/python workshop/rounds/066/skeptic_left.py 4 5 6 7`** (output `skeptic_left.out`) · *workshop round 066, skeptic, refereed by theorist*

`cartanMatrix` stores C[j][i] = number of paths i~>j (`matrix[target][source]`), so C = H^T by definition at T = A, and the child's C = H(T)^T is the same indexing: no mixing of conventions. Sweep (30 + 112 + 420 + 1 584 steps, every vertex with an out-arrow): H never symmetric, C = H^T every time, the transposed arrow reading fails at all 12 098 arrows of the reduced children. The repo's End(T) is End of the covariant projectives (right modules in functional composition, left modules in traversal-order tuples); `\tail` in `mutation.tex` l. 214 is only a macro, "target" is inferred from l. 321, 901, 909. A3/rad^2 hand rebuild matches the repo by arrow/relation shape, not line by line against l. 404 ff. **Limits (referee):** the H code is E-181's (a re-run at n <= 7 of E-181's n <= 8, with the explanation new); `mutateLeftAtVertex` is by its code opposite-mutate-opposite, so the check ties the code to an independent H on A^op and does not show it is Oppermann's right mutation; parallel-arrow, non-monomial, cyclic parents untested. Extends E-181; bears on H-015 (still OPEN).

## E-194 — S-1 item 1, exhaustive at n = 9 -> 8 (1 430 -> 429 rows, 20 -> 11 classes by `classifyLength`): deleting one fixed vertex i from both members of a same-class pair keeps the class for 37.5-48.9% of 147 681 pairs (baseline 17.6%); no fixed i or fixed pair (i, j) is class-compatible. A refinement of E-114, same rates
*2026-10-14* · **`timeout 10m .venv/bin/python workshop/rounds/065/experimentalist_delcompat.py 9`** (3 s from the cached class maps `experimentalist_classes_n8.csv`, `_n9.csv`; the cold classification is regenerated by `experimentalist_dumpclasses.py` and needs several resumed calls, over 10 minutes) · *workshop round 065, experimentalist, refereed by skeptic*

Rates by deleted vertex: i = 1, 2, 8, 9 0.4887; i = 3, 7 0.4471; i = 5 0.4285; i = 4, 6 0.3750; best off-diagonal (i, i') in {1, 2} x {8, 9} 0.492. Only the 128-row class `P^(0)_(0,8)` and three small classes map to a single n = 8 class at every i; the classes of 377 / 300 / 145 rows map to 5 / 6 / 2. A pair of vertices (i, i') that agrees exists for every pair (94.8% with i = i'), which is nearly trivial (11 target classes). Full 9 x 9 matrix in `workshop/rounds/065/experimentalist.md`; output `experimentalist_delcompat_n9.txt`.

Scope: fixed i or fixed (i, j) only; a rule that depends on the row (E-114's free-end K >= 3 rule) is not excluded; no free-stretch filter (S-1 item 1 as worded), no item 2, nothing at n >= 10; classes taken from the author's cached `classifyLength` output (referee re-ran the counts, not the cold classification; `classifyLength(9)` at the default 10-minute cap stops at 21 classes, 20 only with `resume=True`). **Not new:** E-114 (round 027) has the same rates (0.489 at i = 1, 0.429 at the middle) and "no choice of position", from key-plus-orbit labels over 295 298 ordered pairs with 16 rows dropped; this run adds the exact-class labelling, the per-class image counts and the off-diagonal maximum. Referee: minor revision (cite E-114, matrix, wording), answered; accept as refinement.

---

## E-193 — G2 past the span statement: for parents with no oriented cycle (parallel arrows allowed) the repo's step-7 kernel equals Oppermann's red(Z_1 e_i) as subspaces (proof, Lemma L, plus 7 479 random n = 5..7 pairs, 0 differences); the cyclic case is open and the repo's vertex-simple Cartan is silently wrong there
*2026-10-14* · **`timeout 10m .venv/bin/python workshop/rounds/065/theorist_g2exact.py 12 250`** (25 s, last line `ALL EQUAL`); `theorist_g2cyclic.py` (2 s); `theorist_g2cartan.py 12 250` (about 1 min) · *workshop round 065, theorist, refereed by skeptic*

Statement: for Q acyclic (any n, parallel arrows, any relations of length >= 2), i a vertex with an out-arrow, K(v) = Ker(v) in the same coordinates {(r, p)}: same coefficients, same orientation, no transpose, as to the kernel coordinates (383 of the 7 479 pairs have a multi-term kernel vector). Tests: 12 seeds x 250 pairs, 6 012 with a parallel pair, 2 568 with a binomial relation, 714 with K != 0; the proof is Lemma L (red(B_1 e_i) = rbar.I, rho_1 a carried relation), valid where no path from t(r) returns to i. Generator count (tested, not proved): the repo returns r7 >= g (953 vs 853), excess in 76 pairs; after `_minimalGenerators` the count equals g in 7 478 of 7 479. Cartan check (referee item 4): of the 76 pairs with excess, the 16 with an acyclic child satisfy R C R^T = Cartan of the rewrite, raw and minimal, 16 of 16; the 60 with a cyclic child are unchecked. Cycles: one gate-admitted instance (seed 12, i = 3, acyclic parent, child with the 2-cycle 3 <-> 5): with all paths R C R^T = Cartan(child) so the rewrite is right, but `cartanDiscrepancy` shows 20 nonzero entries and `_minimalGenerators` keeps a redundant relation, because `allPathsBetween` is vertex-simple (the caveat is E-128 / E-171; the instance is new). The J = 0 premise per step is a linear-algebra check (J_i = {x : x rad A = 0}, E-099 / E-171); what no test closes: every parent on a printed path is acyclic, the cancellation step of Thm 1.1 (E-189), the left/right convention, and the Def. 3.2 reading.

Scope: PROOF of K = Ker for acyclic parents; that `Opp` is Oppermann's Z_1 / B_1 and that the rewrite presents End(T) rest on Def. 3.2 and Thm 1.1 of arXiv:1504.02617v1 taken as read (the signs of steps 4-6 compared with `procedure.py` 340-366 by hand, not tested); random multigraphs, rational coefficients, n <= 7; cycles exploratory (one instance, 5 cyclic Nakayama families). No code changed. Referee: minor revision (title, prior record, rho_1 wording, optional Cartan check), answered; accept narrowed.

---

## E-192 — Sizing a J != 0 join search: 0 J != 0 key-kept edges in 128 945 n = 8 edges deep enough to bear on the n = 7 pattern (c0 depth 9, c2 depth 8) and 0 in 52 190 shallow n = 9 edges; a search past that does not fit a 10-minute command
*2026-10-14* · **`.venv/bin/python workshop/rounds/065/toolsmith_jplan.py parse workshop/rounds/065/toolsmith_jplan_n*.txt`** (seconds; walks by `experimentalist_deepreplay.py` per class, outputs `toolsmith_jplan_n{7,8,9}c*.txt`; parent counts `toolsmith_parent.py`) · *workshop round 065, toolsmith, refereed by theorist*

Counts: n = 7 c1, c2: 25 of 174 804 key-kept edges fail `tiltingPlus` (1.4e-4 per edge, 8.7e-4 per parent expansion), first at parent depth 7 (10) and 8 (15). n = 8 c0 (depth 9) and c2 (depth 8, E-155): 0 of 128 945 edges, 0 of 30 028 expansions (rule of three 2.3e-5 per edge, 1e-4 per expansion; expected about 18 at the n = 7 rate); n = 8 c1, c3, c4 (depth 6-7) and n = 9 c0, c1, c2, c4 (depth 5-7) stop at or before the depth where n = 7 failures begin, so they do not bear on the pattern. Expansions per level grow x2.4 per depth; s/expansion about 0.02 (n = 7), 0.03-0.09 (n = 8), 0.1 (n = 9): n = 8 c2 depth 9 about 20 min single process, n = 9 beyond depth 8 hopeless. A J != 0 path between LNAs exists implicitly at n = 7 (walk to parent, J != 0 child, J = 0 join, 25 of 25 under the premise, E-157 / E-160 / E-163); an independent certificate A ~ B is needed for the endpoints of any search that is to test the premise.

Scope: sizing on capped BFS samples (budget caps, not whole classes): n = 8 classes 0-4 of 11, n = 9 classes 0, 1, 2, 4 of 19; the bounds are per edge and per expansion and failures are clustered, so they understate the uncertainty; no depth-9 c0 attempt (about 13 minutes by its own numbers, borderline). Says nothing about J != 0 steps deeper than the sample. Referee reproduced the counts from the saved files (not the 9-minute slice): minor revision (matched expectation, clustering, claim wording), answered; accept narrowed.

---

## E-191 — The E-180 dimension assertion (dim K Q/I' = dim End(T) = child dimensions) holds on 370 n = 7 path edges (classes 1, 2 of the E-157/E-160/E-163 plan, 214 + 156) and 35 n = 10 E-169 edges: 0 failures, 0 unevaluable; drop-one-relation control rejects 1 228 of 1 228 at n = 7
*2026-10-13* · **`timeout 10m .venv/bin/python -u workshop/rounds/063/toolsmith_dimedges.py n10`** (n = 7: `CLS=1 ... toolsmith_dimedges.py n7 0:26`, `CLS=2 ... n7 0:18`, pickles rebuilt with `rounds/050/toolsmith_collect.py`; control `toolsmith_dimedges_ctrl.py`; outputs `toolsmith_dimedges_c1.txt`, `_c2.txt`, `_n10.txt`) · *workshop round 063, toolsmith, refereed by experimentalist*

Scope: dimension assertion only, on edges of the printed paths; the drop-one control was run at n = 7 only (not on the 35 n = 10 edges); equal-dimension wrong ideals on these edges not tested (E-186 does that at the failing steps only). Closes E-186's open item "assertion on the 370 path and n = 10 edges". Says nothing new about J (E-181). Referee re-ran all three sets and the control (833 + 395 rejected): accept, incremental over E-180/E-186.

---

## E-190 — n = 10, the one E-172 group (Phi^18 = I): at the Cartan level Candidate C allows only S^9 ~ [b], b even; the group has two derived classes, not three (90000000 = kA_10/rad^9 is D_10 and joins class 0); at n = 11, 638 periodic-Phi indefinite LNAs in four Coxeter groups all have signature (2,0,9), so C is not moot there
*2026-10-13* · **`.venv/bin/python workshop/rounds/063/maverick_cartanC.py`** (about 2 s), **`timeout 10m .venv/bin/python workshop/rounds/063/maverick_n11periodic.py`** (about 40 s) · *workshop round 063, maverick, refereed by theorist*

Scope: n = 10, representatives 00000030, 34504030, 50505000, 90000000, exact Cartan arithmetic; n = 11 a Coxeter-key/signature census over all 16 796 LNAs (groups of 535, 64, 24, 15; derived classes inside them not counted). Mostly a correction of wording, not a new equivalence: FINDINGS l. 595 counts the tame D_10 class as 321 = E-178's 320 rows + 90000000, and F-045 records "n = 10: 2 orbits into 1". Correction: E-178 and STATE's "3 candidates" should read "2 classes, 1 certified inequivalence" (D_10 vs {34504030, 50505000}, signature (0,0,10) vs (2,0,8)). New: the Cartan table (ord Phi = 18, Phi^a = -I only at a = 9), (a, b) = (9, even) with S^9 = [8] realised on D_10, and 90000000 ~ 00000030 as an equivalent pair the orbit-plus-mirror moves do not join (a long-path control for the join search). Candidate C is closed at n = 10 only. Not computed: S^a on complexes, whether the second class is fractionally CY.

---

## E-189 — Oppermann's Thm 1.1 (arXiv:1504.02617v1, `mutation.tex` l. 264) needs only "no degree-0 loop at i"; its proof gives REnd(T) ~ kM with M non-negatively graded, so End(T) = H_0(kM) and J lives in H_1; J = 0 does not follow from the theorem
*2026-10-13* · reading, no script: `sed -n 264,266p` and `sed -n 895,1043p` of `research/literature/sources/1504.02617v1-oppermann-quivers-silting-mutation.tex` (sha256 prefix 7cdf284fbc3dcd97) · *workshop round 063, scholar, refereed by skeptic*

Scope: a reading of Sect. 7 (lines 895-1043), not a re-proof; the cancellation step (Proposition l. 1027, proof 1032-1042) is a one-paragraph sketch, cited not re-proved; Sect. 8 unread; Sect. 7 items named by line (theorem numbers counted by hand). The hypothesis list duplicates the literature note l. 36-40 and E-181; new: the proof was read, non-negativity of M checked (referee re-derived), and arrows of Q of degree <= 2 suffice for H_0(kM) (scholar's derivation, not in the paper; not checked against E-183's generator count). Parallel arrows are not excluded by the theorem; Step 4 handles loops of degree >= 1, not cycles. What still separates the theorem from "End(T) = the repo's rewrite" is the identification G2 (E-183: span level, acyclic only) and the left/right convention.

---

## E-188 — Floating H-020 rules of width 6 (86 rules, length 11), 7 (130, lengths 10, 11) and 8 (114, lengths 11, 12) pass `verifyMove` at the lengths E-165 skipped: 0 failures in 8 248 applications
*2026-10-13* · **`timeout 10m .venv/bin/python workshop/rounds/062/experimentalist_gaps.py`** (`--plan` first; per-cell counts in the submission; the old `theorist_rulelen.py` silently drops these cells through its `L >= w+5` filter) · *workshop round 062, experimentalist, refereed by theorist*

Scope: `lnaMoves.VERIFIED_MOVES` floating rules, every rule at every one of the five cells, no cap or sample; cells w6 L11 3612, w7 L10 650, w7 L11 1820, w8 L11 570, w8 L12 1596 applications, all 0 failures. `verifyMove` runs its three checks (predicted LNA, every step admissible, Coxeter polynomial unchanged); package code unchanged, commit 4f5a46d. With E-159, E-165 and `lengthsToCheck` each width 6..8 floating rule is now checked at every length from w+1 up to 12 (w = 6, 7) or 13 (w = 8); length 13 is complete only for w = 8. Not covered: anchored rules, widths 9..11, lengths above 13. The referee re-ran the 10/7 cell and two shards of 11/8: identical counts. Closes the E-165 length gap; H-020 status unchanged.

---

## E-187 — Proof, relative to the repo's `procedure` steps 1-7 (not the paper), of the single-mutation LNA rule of E-182 for right mutations, both "only if" cases and the Catalan factorisation C_{v-1} C_{n-1-v}; machine-checked per vertex n = 4..10
*2026-10-13* · **`timeout 10m .venv/bin/python workshop/rounds/062/theorist_t7check.py 4 10`** (about 1m43s; "violations: none") · *workshop round 062, theorist, refereed by skeptic*

Scope: right mutation of an LNA at one vertex v. Rule: the gate passes (fails exactly when a relation ends at v+1) and (r_v = 2 or v = n-1); the result moves (r_{v-1}, r_v) := (2, 0). "Covered from the left" reduces to the gate plus r_v = 2. r_v = 0 gives n-1 arrows and a vertex of out-degree 2, r_v >= 3 gives n arrows with out-degree 2: neither is a line. Per-vertex counts C_{v-1} C_{n-1-v} (E-182's conjecture) proved by a bijection and checked n = 4..10 (referee: n = 4..9). The step that the result ideal is generated by the displayed relations is a path-class argument from steps 4-7, relative to the repo's reading of the procedure; the machine run (image equals r') is the only check of that reading. Left mutation by duality, not re-proved. The paper arXiv:2112.08129 was not re-read. E-182's observation of non-monomial relations at n = 6, r_v >= 3 not re-checked (the proof does not use it). Upgrades E-182's "proof only sketched"; H-010 stays SUPPORTED.

---

## E-186 — At n = 7 the End(T) comparison (`symcheck2`, E-174) rejects all 1 392 equal-dimension non-isomorphic variants in a line-point x bilinear-form family at class 1 step 12 and all 18 distinct non-isomorphic one-or-two-relation replacements at the 9 class-2 failing steps, and accepts all 594 isomorphic ones; the E-180 dimension assertion cannot reject any of them
*2026-10-13* · **`timeout 10m .venv/bin/python workshop/rounds/062/skeptic_wrongalg2.py`** (class 1 about 40 s; outputs `skeptic_wrongalg2_c1.out`, `_c2.out`; pickle sha256 in the submission, step 12 is `recs[12]` of `c1.pkl`) · *workshop round 062, skeptic, refereed by toolsmith*

Scope: n = 7, label-preserving iso, wrong algebras keep the child's quiver. Class 1 step 12 (two parallel pairs): 2 560 variants (three killed points among 4 of P^1 each, times a bilinear form phi on the 5->7->4 pair), 1 968 of equal dimension and Cartan: 1 392 non-iso (960 rank 2 with a coincident point pattern, 432 rank 1), 576 iso; truth by orbit counting under GL2 x GL2. Class 2: 36 distinct equal-dimension ideals (18 non-iso, 18 iso) from replacing one or two relations by a monomial or +-1 binomial; truth over the full torus by GF(13) (arithmetic mod 13, not over C); no parallel arrows asserted. 0 disagreements. Closes E-177's open cases (step 12, class 2). Soundness of "iso" is therefore not vacuous against equal-dimension wrong algebras in these families; it still says nothing about J (E-181) and is not shown for other families, the 370 path edges or the n = 10 edges.

---

## E-185 — H-017 at n = 9: a cord-bearing tree-quipu positive control passes (3033030, L = 5 in 3 of 3 members, L = 6 in 1 of 1, all defect 2); depth-5 census of the 9 outside LNAs has no member with relations <= cords (restates E-065)
*2026-10-12* · **`timeout 10m .venv/bin/python workshop/rounds/061/maverick_cordcontrol.py`** (modes `plan`, `--run`, L = 6 output in `maverick_cordcontrol_L6.txt`; control about 173 s at L = 5, 376 s at L = 6) · *workshop round 061, maverick, refereed by experimentalist*

Scope: n = 9 only, monomial tree quipus, Coxeter guard on. Control: 3 members of ONE LNA (3033030) at L = 5, plus 1 member at L = 6, all with relations = cords + 2; the source is found at depth L and not at L - 1 (the referee re-ran L = 5: 3 of 3 hits, none at depth 4). Sources are forward-reached, so this tests completeness of the search on reachable members, not detection of a defect <= 0 member. No defect-1 source was used; nothing at n >= 10 or depth >= 7.

Findings: (1) the search behind H-017 already records the relation set of every member, so "a search that sees relations" exists (E-162 concerns invariants, not the search). (2) The "no positive MONO control" worry in H-017's header comes from E-089 / E-094, which are about *cycle* members (E-103: "cord member" there is not the GLOSSARY quipu cord); H-017's candidates are trees, so those controls do not bear on it. (3) Depth-5 census over the 9 outside LNAs, 32 (path length, cords, relations) cells: none with relations <= cords (a restatement of E-065 and its depth 4-6 tally). Consequence for T6: parked as search-only and refutation-only; no deeper search until a proof route or an overnight depth-7 census; H-017 stays OPEN.

## E-184 — n = 10, E-169 group-A paths: all 35 edges pass the independent Hom(T,T[+-1]) test; at n = 10 the test rejects 312 of 665 wrong-vertex / wrong-direction steps and agrees with `tiltingPlus` on 700 of 700; at n = 7 class 2 it rejects 9 of 9 J != 0 steps (Hom(T,T[-1]) = 1) where Cartan alone accepts
*2026-10-12* · **`.venv/bin/python workshop/rounds/061/toolsmith_homn10.py plan`**, then `n10` (about 3 s) and `toolsmith_homn10_power.py` (about 30 s); control output `toolsmith_homn10_ctrl_c2_out.txt` (pickle rebuild about 377 s, not re-run by the referee) · *workshop round 061, toolsmith, refereed by skeptic*

Scope: Cartan level plus Hom dimensions, generation of K^b(proj) by T assumed (E-168); one start (05040330 -> 33460000), 5 paths, 35 edges, no parallel arrows. Test is `skeptic_tilt.stepTest` (round 050), independent of `tiltingPlus`, `perI` and the gate. Cartan convention: H[i][j] = dim Hom(T_i,T_j) equals Cartan(child)^T. Power at n = 10 is only against non-walk steps (353 of the 665 wrong steps pass and are tilting by `tiltingPlus`); no genuine J != 0 step at n = 10 is known, and the 16 class-1 n = 7 failing steps were not rerun.

Result: Hom(T,T[-1]) = Hom(T,T[1]) = 0 on all 35 edges, so the J = 0 premise for the group-A merge is checked at the Hom level, not only by the gate (E-169) or End(T) (E-174, which cannot see J, E-181). It is Ladkani's criterion restated (as in E-161), so it adds code independence at n = 10, not new information about J.

## E-183 — G2 as a span statement: repo step 7 (`_relationsOutOfMutatedVertex`) spans red(Z_1 e_i), the degree-2 generators out of i in Oppermann's model (arXiv:1504.02617), for acyclic quivers: 35 hand pairs (n = 5) and 573 seeded random pairs (n = 5, 6; 19 multi-term), 0 differences
*2026-10-12* · **`.venv/bin/python workshop/rounds/061/scholar_g2.py`** (about 10 s, last line ALL EQUAL) · *workshop round 061, scholar, refereed by theorist*

Scope: acyclic loopless quivers, span level only. The Oppermann side is the scholar's own model of Z_1 e_i (kernel of d on words p r q in the free path algebra, red = drop words with q nonempty), read from Construction 3.1, Definition 3.2 and the Section 7 proposition (LaTeX of e-print 1504.02617 read; theorem numbers counted by hand, not compiled); Ex. 4.2's final answer was not recomputed, and Ex. 4.2 mutates at vertex 2 where step 7 is empty on both sides (it tests steps 4-6 only). Sign and transpose are not tested (a span comparison cannot see a scalar per generator); the referee ran 2 786 random pairs (n = 5, 6; 255 multi-term), 0 differences. Not covered: cyclic quivers, parallel arrows, Q^(>=3), the repo's real walk steps (E-151), the count of generators (as against spans), and the lemma that a minimal set of degree-2 arrows is Z_1 e_i modulo Z_1 A and left multiples (Construction 2.2 taken as given).

Result: the identification G2 of E-181 holds as a span statement. Consequence for T5: E-181's conditional loses G2 at span level; what remains is Thm 1.1 (statement matched, proof not read), generation by T (E-168), and that End(T) = H_0 cannot see J, so the live item is the premise J = 0, which this does not touch.

## E-182 — All LNAs of length n = 5..10: a right LNA mutation gives an LNA iff the arrow is not covered from the left and r_v = 2 (or v = n-1); it slides a length-2 relation one place left; E-153's "exactly 2 per LNA" is an average; the 17 listed k = 3 one-bystander cap-cut cells of E-152 are inert (checked, not proved)
*2026-10-11* · **`timeout 10m .venv/bin/python workshop/rounds/059/experimentalist_which.py 8`** then `experimentalist_rule.py 8`; cap-cut rows `experimentalist_capcut.py right 3 4 -1 1` (`--plan` lists rows); n = 6 failure modes `experimentalist_fail.py 6` · *workshop round 059, experimentalist, refereed by theorist*

Scope: rule checked on every LNA of length 5..10 and every vertex (n = 10: 4862 LNAs), 0 mismatches in the rule, the image and the left mirror; the referee re-ran n = 7, 8 (0 mismatches), not n = 9, 10. Proof only sketched; the Catalan factorisation of the per-vertex counts C_{v-1} C_{n-1-v} (sum C_{n-1}) is a conjecture checked on per-vertex counts at n = 7, 9, 10. At n = 6 the 84 possible non-LNA mutations have no parallel arrow (extra arrow with non-monomial relations at r_v >= 3). Cap-cut: pair (8:3)(9:3), k = 3, margin 2, listed one-bystander cells only, every row reaches 1..12 LNAs with minimum overlap 2, lowered 0; nothing for k > 3 or two bystanders.

Rule: with r_j the length of the relation starting at arrow j, the right mutation at v is an LNA iff no earlier relation covers arrow v and r_v = 2 (or v = n-1); the result moves (r_{v-1}, r_v) := (2, 0). Changed starts lie in {v-1, v} (E-153 had {v-2, v-1, v}). The number of LNA results per LNA ranges 0..9 at n = 10; the total is 2 C_{n-1}, so E-153's title "exactly 2" holds only on average. Single-mutation form of F-020's lone slide. Open: proof of the rule and of the factorisation; two-bystander and k >= 4 cells (OVERNIGHT proposal not made).

## E-181 — dim End(T) = Cartan(rewrite) (transposed) at all 8 152 loopless steps of LNAs and duals n = 4..8 (about 3 400 with J != 0) and 38 parallel-arrow steps (n = 7); End(T) = H_0 and J lives in H_1 (End(T) = the rewrite's algebra conditional on one identification, G2)
*2026-10-11* · **`timeout 10m .venv/bin/python workshop/rounds/059/theorist_enddim.py 7`** (n = 8: 167 s), `theorist_enddim2.py 7 8 600` (~4 min) · *workshop round 059, theorist, refereed by skeptic*

Scope: dimension level only, acyclic, no loops, n <= 8 for the full sweep (30 + 112 + 420 + 1584 + 6006 steps, no gate), 38 steps from 7 parallel-arrow parents at n = 7; the referee re-ran n = 6, 7 (0 mismatches), not n = 8 nor the parallel-arrow script. Cartan(child) equals the transpose of dim Hom(T_i, T_j) at every step, one uniform op convention (never a mix); Hom(T,T[1]) = 0 everywhere; R C R^T - Cartan(child) = -dim Hom(T,T[-1]) everywhere. Proof part conditional on Oppermann arXiv:1504.02617 Thm 1.1 (statement matched in the LaTeX, proof and version not checked): REnd(T) is a non-negative dg quiver algebra, so End(T) = H_0 and Hom(T,T[-1]) = H_1; J != 0 changes H_1 only. Hence the End(T) comparison of E-174 cannot discriminate J = 0 from J != 0 (a theorem, not an accident of 25 steps). **Not proved: G2**, that the repo's step 7 gives exactly the relations of the degree-2 generators; "End(T) = rewrite's algebra" rests on G2 plus the dimension agreement. Hand-checked A5 instance of G2 not done. Narrows T5's live item to G2 (E-179).

## E-180 — `compare2` asserts dim K Q/I' (from `crels`) = dim End(T): the 25 true n = 7 children (16 class 1, 9 class 2) still pass and are iso; deleting any one relation is rejected in 125 of 125 cases (86 class 1 incl. all 7 for step 12 with two parallel pairs, 39 class 2) where the old iso test accepted 125 of 125
*2026-10-11* · **`CLS=1 timeout 10m .venv/bin/python workshop/rounds/059/toolsmith_dimcheck.py`** (CLS=2 likewise; pickles via `workshop/rounds/050/toolsmith_collect.py 7 CLS 20000 /tmp/tsm/cCLS.pkl 100`) · *workshop round 059, toolsmith, refereed by maverick*

Scope: n = 7, classes 1 and 2 failing steps, label-preserving, wrong algebras = the child's own `crels` with one relation deleted. The dimension compared with comes from the same `child_info`; equal-dimension wrong algebras at step 12 and class 2 not tried; the 370 path edges and the n = 10 edges not rerun with the assertion. Code: `workshop/rounds/057/toolsmith_endt2.py` (additive: `quotient_dims`, `dimcheck`). Closes the E-177 request for the dropped-relation control; the referee re-ran both classes (86, 39 rejected; 16/16, 9/9 iso).


## E-177 — At n = 7 class 1, the E-174 End(T) comparison rejects 280 of 280 equal-dimension killed-line variants of the child (7 parallel-arrow failing steps) and accepts all 168 isomorphic ones; dropping a relation is accepted 47 of 47, so "iso" takes the relation set as input
*2026-10-11* · **`CLS=1 timeout 10m .venv/bin/python workshop/rounds/058/skeptic_wrongalg.py`** (~1 min; pickle `/tmp/tsm/c1.pkl` rebuilt with `workshop/rounds/050/toolsmith_collect.py 7 1 20000 /tmp/tsm/c1.pkl`, sha256 prefix 623f9df0ea710a88, 231761 bytes) · *workshop round 058, skeptic, refereed by theorist*

Scope: n = 7, class 1 only; the 7 failing steps (c1 numbering of E-174: 0, 1, 2, 3, 8, 10, 11) whose child has exactly one parallel pair and 3 line-type relations; one family of wrong algebras (re-chosen killed line among [1:0], [0:1], [1:1], [1:-1], 4^3 = 64 per step, 448 in all, all with the true child's quiver, Cartan matrix and independently recomputed dimension); label-preserving isomorphism only. Step 12 (two parallel pairs), class 2, n = 10 and wrong algebras produced by the search not done.

Result. Truth by independent computation: 168 variants isomorphic to the child, 280 not. The comparison (`symcheck2`) says iso on 168 of 168 and `NO label-preserving iso` on 280 of 280 (verdict strings counted; no timeouts or errors). Power is against coincidence patterns of the three killed points (three points of P^1 have no moduli). Separately, dropping one relation (47 variants, 8 parallel-arrow steps incl. step 12) gives a strictly larger algebra and the test still says iso 47 of 47: the code compares arrow counts and Cartan with the child's dimensions and never checks dim K Q/I' against dim End(T), so soundness of "iso" requires `crels` complete.

**Consequences.** E-174's 25/25, 370/370, 35/35 are not vacuous on parallel-arrow relations; they still say nothing about J (End(T) is iso to the child at J != 0 steps too) and depend on `crels` being complete. Open for the toolsmith: make `compare2` compute dim K Q/I' from `crels` and assert equality.

---

## E-178 — At n = 10, one certified-inequivalent pair of the Phi^18 group (90000000 vs 50505000): the J = 0 join test finds no join through depth 6 + 6 (J0), 5 + 5 (gate + key); a 7-step equivalent pair (34504030 ~ 50505000) joins at 4 + 4
*2026-10-11* · **`timeout 10m .venv/bin/python workshop/rounds/057/experimentalist_powerjoin.py 10 90000000 50505000 6 J0`** (424 s; depths 3-5 in 11, 39, 140 s; control `... 10 34504030 50505000 4 J0`, 31 s; group structure `workshop/rounds/058/maverick_group.py`) · *workshop round 058, maverick, refereed by skeptic*

Scope: n = 10; the one live E-172 group (Coxeter polynomial (T+1)^2(T^2-T+1)(T^6-T^3+1), Phi^18 = I) has 4 key-and-orbit classes: class 0 (320 rows, one orbit, includes 00000030) and singletons 34504030, 50505000, 90000000. 34504030 ~ 50505000 (F-037, E-032), so there are 3 derived-equivalence candidates and 2 certified inequivalences by the F-047 profile criterion ({0} vs {1,2}, {1,2} vs {3}); 0 vs 3 share a profile. One pair run: J0 to depth 6 per side, gate + key (ALL) to depth 5 (identical reach sets, so no J != 0 step enters these balls through depth 5); no Hom test.

Result. 0 joins at depth 3, 4, 5, 6 (reach 373/185, 1325/588, 4273/1823, 12855/5438). Controls: 34504030 ~ 50505000 joins at 4 + 4 (reach 275/588, 28 meetings, shortest total 7); in class 0, 00000030 ~ 00000230 (total 4) and ~ 20000030 (total 1) join, 00000030 vs 30000002 (same orbit) misses at 4 + 4. So the empty join at 6 + 6 is what the premise predicts, and is stronger than E-175 because a 7-step control joins at 4 + 4 from the 50505000 side, but it does not test the premise (no J != 0 step in the balls) and the 90000000 side has no long-path control. Depth 8 + 8 projected ~1 h per mode per pair (not approved, not added to OVERNIGHT.md).

**Consequences.** None for any finding. Second specificity datum for the join test, same weakness as E-169/E-175.

---

## E-179 — Round 058 literature housekeeping and T5 triage: the E-171 citation corrections applied to six files; E-151's failing steps contain E-147's class-2 D = 0 steps exactly and 12 of the 16 class-1 failing pairs by rerun, E-147's 13 class-1 steps not reproduced
*2026-10-11* · **`research/literature/README.md` rows 26, 37 and four more files (patches in `workshop/rounds/058/scholar_litfixes.md`)**; containment rerun with scratchpad copies of `workshop/rounds/043/skeptic_c2.py` and `workshop/rounds/046/skeptic_collect.py` (not committed) · *workshop round 058, scholar, refereed by toolsmith*

Scope: reading plus one rerun at n = 7 classes 1, 2; no arXiv fetch. Oppermann 1504.02617 theorem numbers UNVERIFIED (no LaTeX in `sources/`).

Result. Applied: README rows 26 and 37 (AI Thm 2.32(b) is an iff for *tilting*, not for derived equivalence); `1504.02617` summary lines 132-133 (2.32(a) left, 2.32(b) right; `Hom(T,T[<0])` is the part of Def. 2.1(b) beyond silting); Pavon summary line 70 (Cor 3.6 as printed has no "monomial" hypothesis; its Example 3.4 needs one); Rickard provenance clause; three annotations in `syntheses/001`. Containment (T5 item 1): class 2, E-147's 9 D = 0 steps = E-151's 9 failing (parent, v) pairs; class 1, a rerun gave 12 D = 0 pairs, all among E-151's 16, but did not reproduce E-147's 13 (8 Cartan-distinct steps, 56 distinct J != 0 steps against E-147's 67, under load), so the class-1 containment is open. T5 triage: one live item, "End(T) = the repo's rewrite on J = 0 steps" (proof or Oppermann citation); the orbit-data and reverse-loss (E-149) items are not premise items; whether E-149 affects E-160/E-175 negatives is a guess, unchecked.

**Consequences.** H-015 stays OPEN. No finding changes.

---

## E-174 — At n = 7 (classes 1, 2) End(T) is isomorphic to the next algebra at all 25 failing J != 0 steps (the 8 parallel-arrow ones now decided) and on 370 of 370 path edges, plus 35 of 35 n = 10 E-169 edges; the comparison does not discriminate (Hom(T,T[-1]) != 0 at 25 of 25)
*2026-10-10* · **`CLS=1 timeout 10m .venv/bin/python workshop/rounds/057/toolsmith_endt2_run.py fail`** (also `paths 0:40`, CLS=2, `toolsmith_endt2_n10.py run 0:5`, `toolsmith_endt2_hom.py`; pickles rebuilt with `workshop/rounds/050/toolsmith_collect.py 7 <c> 20000`, ~10 min each) · *workshop round 057, toolsmith, refereed by skeptic*

Scope: n = 7 classes 1, 2 (E-151 walk rebuilt at 20 000 expansions; keys of the 28 + 18 logged children/parents reproduced) and the five n = 10 E-169 paths; label-preserving isomorphism K Q_c/I_c -> End(T) over the algebraic closure, with matrix-valued identification of parallel arrows (one Rabinowitsch variable per block); Hom over Q. The dimensions of the child algebra and the completeness of its relation set `crels` are inputs, not outputs, of the test. Generation of K^b(proj) by T not re-tested here (E-168). Not covered: n = 8, class-2 negative control, an equal-dims wrong-algebra control.

Result. The 8 parallel-arrow failing c1 steps left undecided by E-167 are decided, all iso: 16 of 16 c1 and 9 of 9 c2 failing steps are iso (0 undecided). On the E-157/E-160/E-163 paths: 370 of 370 edges iso (c1 214 with 56 parallel-arrow edges, c2 156); E-169 n = 10: 35 of 35 iso (max Hom dimension 1, the weakest check). Hom(T,T[-1]) != 0 at 16 of 16 c1 and 9 of 9 c2 failing steps (skeptic's `stepTest`), so "J != 0 at 25 of 25" is computed. Because End(T) is also iso to the child at every J != 0 step, the End(T) comparison did not discriminate at any failing step; only Hom(T,T[-1]) separates them. Relation-level power: replacing a binomial by its first term is rejected 9/9; coefficient doubling is absorbed 9/9 (expected).

**Consequences.** Closes the "8 undecided parallel-arrow cases" of T10 (E-167): all 25 failing steps are decided at quiver level, label-preserving. It does not strengthen the J = 0 premise: the lemma "End(T) = mutation algebra at every step" is a conjecture on n = 7 and one n = 10 start. Open: equal-dims wrong-algebra control with a parallel pair.

---

## E-175 — At n = 9, one pair: the J = 0 join test finds no join of the certified-inequivalent F-010 pair through depth 6 + 6, a weak specificity datum; no J != 0 step occurs in the balls, so it cannot test the J = 0 premise
*2026-10-10* · **`timeout 10m .venv/bin/python workshop/rounds/057/experimentalist_powerjoin.py 9 3060000 3304000 6`** (310 s; controls and Hom test in the submission) · *workshop round 057, experimentalist, refereed by theorist*

Scope: n = 9, F-010 pair 3060000 vs 3304000 (equal key, Z-conjugacy profile of F-047 differs, certified inequivalent by Ladkani Cor 3.15) and 4 certified-equivalent controls; gate + key-guard balls of depth <= 6 per side, relabelling-aware meet (WL hash + VF2, as E-169); Hom test on depth <= 4. n = 10 not run. Run from the repository root.

Result. 0 joins for the inequivalent pair at depth 2..6 (balls 4080 and 2304 at depth 6). Equivalent controls: 3060000 ~ 3030000 joins at total 5; 3060000 ~ 6000030 only at 6 + 6 (total 9, 178 meetings); 2223030 and the second-quipu pair miss at 4 + 4. So a non-join at 6 + 6 is weak evidence of specificity (one pair; controls need up to 6 + 6). In every ball the J = 0 ball equals the gate + key ball, and all 1551 DFS-tree edges up to depth 4 have J = 0 and Hom(T,T[+-1]) = 0: the run is circular given the premise and checks the implementation, not the premise. E-151 puts first J != 0 failures at parent depth 7-8, outside depth 6.

**Consequences.** None for any finding. Gives the first specificity datum for the join test; the same weakness as E-169 (no J != 0 step) persists. Proposal kept for OVERNIGHT (not added): F-010 pair at depth 8 + 8.

---

## E-176 — T1/T2 breadth note: no linear letter-statistic fit predicts k(c) (17 recorded values, 11 independent of 33x; leave-one-out best SSE 54.4 / 48.3, at most 6 of 17 / 3 of 11 exact); the orbit of 333@0 and 333@(n-6) is the 444 orbit at n = 13..16, and at n = 14 it is mostly not 33y rows
*2026-10-10* · **`timeout 10m .venv/bin/python workshop/rounds/057/theorist_kfit.py [no33]`**, `theorist_same.py 14` (also 13, 15, 16), `theorist_breakdown.py 14` · *workshop round 057, theorist, refereed by scholar*

Scope: linear models with 1-3 letter statistics on k values of E-064 (n = 13, 12 cores) and E-067 (33x, x = 3..8); row sets under `freeMoves.REDUCED` (limit 300 000, all closed) at n = 13..16 (sizes of the 444 orbit 2386, 3767, 5648, 8134; other 333 placements disjoint, sizes in the submission); word breakdown at n = 14 only. Orbits of the reduced walk, not derived equivalence. The row-set equality is E-090's J label (`J = {0, n-6}` for `444`) and E-067 (`444@o` in the orbit of `333@0`) made explicit; only the explicit set comparison, the fit and the breakdown are new.

Result. T1: no cheap rule; only linear letter statistics tried, a drift-based rule untried. T2: at n = 14 the 3767 rows of the 444 orbit have 2871 distinct trimmed words, 3442 rows of trimmed length >= 5, about 20 rows `33y`; so E-067's claim concerns only which `33y` rows share an orbit, not the orbit. Proposal: T1 and T2 (as stated) for the round-060 ledger's closure; the live question is what makes the 444 orbit so large.

**Consequences.** E-067's upper bound is not a statement about the orbit (as its title already limited). No H- or F-status changes.

---

## E-171 — Citation audit against the LaTeX: Aihara-Iyama Thm 2.31 and 2.32(b), the whole-T reading of J = 0, and CHZ Prop 3.5 / Cor 3.6 are as the record cites them, except that Cor 3.6 states no "monomial" hypothesis (a 5-vertex non-monomial example separates its two forms)
*2026-10-09* · **`timeout 10m .venv/bin/python workshop/rounds/055/scholar_chz_nonmonomial.py`** (citation table, 20 rows, in `workshop/rounds/055/scholar.md`) · *workshop round 055, scholar, refereed by skeptic*

Scope: AI sections 1, 2 (to Thm 2.53), 3.1-3.7 and CHZ 1.4, 3.1-3.6, 3.12-3.21 of the two LaTeX sources in `research/literature/sources/`; AI section 4 not read; CHZ proofs of Props 3.18, 3.19 not re-derived. Result: AI 2.31 and 2.32(b) are Theorems with no monomial, acyclic or Hom-finite hypothesis (only M tilting); AI Thm 2.50(c) is the vertex form (v loopless: Hom(S_v, sum of the other P_j) = 0, all J_i = 0) and equals CHZ Prop 3.5(2) at S = {v} on any finite-dimensional algebra (Lemma L1, our own identification). The J = 0 premise is a whole-T condition: the proof of 2.32 gives Hom(N,N[<0]) = 0 from Hom(N,D[<0]) = 0, so "silting but not tilting iff some J_i != 0" follows from 2.31 + 2.32(b) (the paper does not print that sentence); the "half shown" gap of E-130 is closed. CHZ Cor 3.6 is stated for kQ/I with no "monomial" hypothesis; its Example 3.4 silently needs one. Counterexample on 5 vertices (a:1->2, b:2->4, c:1->3, d:3->4, e:4->5, I = <(ab+cd)e>, S = {4}): Prop 3.5(2) fails, Cor 3.6(2) holds. "Cor 3.6 is an iff for monomial I (all LNAs)" is the scholar's own derivation, not printed in CHZ. Wording slip: "left approximation of P_v" in E-364/E-419 should read right (right modules).

**Consequences.** H-015's literature caveat ("unread, UNVERIFIED") is lifted: both papers are read; the corrections are annotated at EXPERIMENTS lines 245, 303, 319, 321, 357, 364, 419, 774, 900. What stays unproved is that End(T) equals the repo's rewrite (E-167 covers 13 edges). Pending edits the chair did not make: `research/literature/README.md` lines 26, 37, `1504.02617-quivers-for-silting-mutation.md:133`, `rickard-morita...md:9`, `syntheses/001...md:37,85,190,194-196` (listed in `workshop/rounds/055/scholar.md`).

---

## E-172 — Hochschild cohomology is k on all 6916 LNAs n = 3..10 (recomputation of a theorem), with a relation-bearing control; at n <= 9 no certified-inequivalent LNA pair shares a key and F-047 profile; the only live pair for a finite-order-Phi invariant is one n = 10 group of 4 classes (supersedes E-170)
*2026-10-09* · **`.venv/bin/python workshop/rounds/054/maverick_hhsweep.py 10`**, `workshop/rounds/055/maverick_control.py`, `maverick_recon.py 10`, `maverick_phiorder.py` · *workshop round 055, maverick (revision of 054), refereed by scholar*

Scope: HH on n <= 10 is a code check of 2312.14699 / 0805.1018 Prop 5.1, no new information. Controls: rad^2 = 0 on the crown-plus-sink quiver gives (1,2) (hand value |Q1|-|Q0|+1 = 2), the same quiver without the relation (1,), the same relations on a linear quiver (1,): all-(1,) is not a relation-handling bug. Counts reconciled with F-047: "key" = Coxeter polynomial; F-047's units are 113 orbits, 25 groups; adding the mirror join gives 71 classes, 16 groups, the same 3 splits; the 13 unresolved groups at n = 10 are uncertified. At n <= 9 no certified-inequivalent pair shares key and profile. Phi periodic is a known lemma (0911.5137 Cor 1.9, 1310.1557 2.9); new is only the cross-table: finite-order Phi x certified groups gives 0 groups at n = 9 and exactly 1 at n = 10 (4 classes, char poly (T+1)^2 (T^2-T+1)(T^6-T^3+1), Phi^18 = I matrix-checked, order exactly 18). Object-level Serre-functor periodicity as a candidate invariant: idea, unimplemented; blind on the F-010 pair.

---

## E-173 — At n = 15 the E-146 prediction K0 = 5 for the lone-3 key class (5,6)/(6,5) is confirmed at key level by a one-row witness (also (4,7)/(7,4), n = 17 (6,7)); S-1 stays open
*2026-10-09* · **`.venv/bin/python workshop/rounds/055/toolsmith_s1witness.py`** (3 s), `toolsmith_s1plan.py 15` (sizing) · *workshop round 055, toolsmith, refereed by theorist*

Scope: lone-3 cores, Coxeter key only (not derived class); head-image key != tail-image key of the same row by `removeVertex`; (5,6) and (6,5) are mirrors so equal key is forced. n = 11, 13 reproduce E-146 / E-141; n = 16 (6,6) vacuous. The full class scan has 2 674 440 rows, ~3 ms/row, ~8000 CPU-s (about 33 min on 4 cores as 24 shards of ~6 min); not run, not expected to change the key-level verdict, orbit structure (cf. E-141's 4349 + 674) unknown. Not computed: class-level counts, derived classes, non-lone cores, S-1 items 1-3 of STEERING.

---

## E-168 — Generation of K^b(proj A) by the one-step complex T holds at every step whose mutated vertex has no loop (two-line cone argument); loop-freedom verified on the 370 edges of the 44 printed E-157/E-160/E-163 paths (n = 7, classes 1, 2); Hom(T,T[1]) = 0 on 2145 steps, Hom(T,T[-1]) != 0 on all 16 failing J != 0 steps (dim 1 x14, 2 x2)
*2026-10-09* · **`.venv/bin/python workshop/rounds/054/theorist_gen.py lna 7`**, `... theorist_gen.py path13`, `timeout 10m .venv/bin/python workshop/rounds/054/theorist_loops.py /tmp/tsm/c1.pkl 1` (and `c2.pkl 2`; pickles from `workshop/rounds/050/toolsmith_collect.py`, 519 s / 392 s) · *workshop round 054, theorist, refereed by skeptic*

Scope: the proof is for any finite-dimensional A and any vertex v without a loop, one step at a time. Checks: all LNAs and duals n = 5, 6, 7 (2116 steps at every vertex with an out-arrow, NOT gate-admitted), the 13 E-163 edges, the 16 failing J != 0 steps (n = 7, class 1); loop/cycle check on the 44 paths of E-157, E-160, E-163 (class 1: 26 paths, 214 edges; class 2: 18 paths, 156 edges): 0 loops, 0 oriented cycles, 0 irreproducible steps. For a step outside these sets, "no loop at v" is a hypothesis.

Proof: no loop gives P_h a summand of T for every arrow v -> h, so M = (+)P_h is in add(T); the triangle P_v -> M -> T_v puts P_v in thick(T); the other P_i are summands. Empty M is covered (T_v = P_v[1]). Finite global dimension and Aihara-Iyama are not used. The elementary argument is already in `research/literature/rickard-morita-theory-derived-categories.md` (~line 78); what is new is the explicit hypothesis and the check on the walk data. The H1-H3 columns of the script are premises of the proof, not tests; the content is in the Hom columns. Hom(T,T[1]) = 0 is empirical.

**Consequences.** The "generation assumed" caveat of E-161, E-166, E-167 is closed for the 370 printed edges; the J = 0 premise reduces to Hom(T,T[-1]) = 0 (the failing steps are silting but not tilting, consistent with E-130). It does not give End(T) = next algebra (E-167 quiver level on 13 edges only; Cartan level elsewhere). Review: skeptic, minor revision, required items done.

---

## E-169 — At n = 10, the group-A merge 05040330 -> 33460000 has 5 explicit 7-step tilting-only paths (4 + 3 relabelling-aware meet in the middle), 35 of 35 edges gate-admitted, J = 0 and key-keeping; none of the 5 meetings is labelled-equal
*2026-10-09* · **`timeout 10m .venv/bin/python workshop/rounds/054/experimentalist_amerge.py fwd 4 F4.pkl`**, `... amerge.py back 3 B3.pkl`, `... experimentalist_amerge_join.py F4.pkl B3.pkl 5` (output `experimentalist_amerge_out.txt`; non-vacuity `experimentalist_amerge_nonvac.py`) · *workshop round 054, experimentalist, refereed by toolsmith*

Scope: n = 10, one start (LNA [0,5,0,4,0,3,3,0]), the 42 members of orbit 33460000 in the E-164 checkpoint, joins of total length 7 only (forward depth 4, backward depth 3); parallel-arrow quivers skipped. Ends are isomorphic (structure graph, VF2) to the target member. E-033 section 4 already recorded a 7-step link (9 paths, 5 checked); new are the explicit signed paths, the `tiltingPlus` replay, and the relabelling-aware join. The labelled `quiverKey` test fails on these 5 meetings (so the labelled join of E-164 could not find them; nothing is claimed about `meetingPoints` in general). J = 0 is consistent with the gate; 1202 gate-admitted n = 10 edges were examined and none has J != 0, so this test is not shown able to fail here. A labelled-key comparison of each end with its member printed True in the author's run while the referee found differences: unreconciled, not relied on. Generation is now proved per step (E-168) at loop-free steps.

**Consequences.** The group-A merge needs no J != 0 step on these paths; with F-037 (E-164) both n = 10 merges are replayed J = 0. Thread T10 (d) loses its "group-A witness" item.

---

## E-170 — Hochschild cohomology of all 6916 LNAs at n = 3..10 is k in degree 0 (recomputation of a theorem; confirms 2312.14699 and 0805.1018 Prop 5.1); at n <= 9 every certified-inequivalent LNA pair sharing a key is already separated by the F-047 profile
*2026-10-09* · **`.venv/bin/python workshop/rounds/054/maverick_hhsweep.py 10`**, `maverick_pq.py 6 7 8 9`, `maverick_pq.py 10` (outputs in `workshop/rounds/054/`) · *workshop round 054, maverick, major revision (not accepted; recorded as a run)*

Scope: whole-LNA key groups, not the `--max-word 4` core catalogue. The HH half is not new (2312.14699 literature note, 0805.1018 Prop 5.1, idea 22 dead); the code's positive control uses poset incidence algebras, which have no relations, so it does not test relation handling. The pair half holds only under the author's definition (certified-inequivalent pair with equal key and equal F-047 profile); the denominators (40 key groups, 16 with >= 2 classes, 13 unresolved at n = 10) are not reconciled with F-047's "25 cospectral groups". Nothing promoted to a finding.

---

## E-166 — At n = 7, under the J = 0 premise, all 33 edges of the three E-160 paths (c2 child 6, c1 child 5, c1 child 12) pass the Hom(T,T[±1]) = 0 test with Cartan(End T) equal to the child's Cartan matrix; 23 of the 25 failing children have an edge-tested path, c1 children 13 and 15 only by key equality
*2026-10-09* · **`workshop/rounds/053/skeptic_replay3.py`** (commands in `workshop/rounds/053/skeptic.md`; per-edge output `skeptic_replay3_*.txt`, `skeptic_key13_out.txt`, `skeptic_key15_out.txt`) · *workshop round 053, skeptic, refereed by theorist*

Scope: n = 7, key classes 1 and 2; the three paths printed in E-160 (12 + 12 + 9 = 33 edges); E-151 walk rebuilt at 20 000 expansions. Test written without `tiltingPlus`, `perI` or the gate (code-independent; same verdict as the gate at every edge, so no new information about J). Cartan level only: this is Cartan(End T) = Cartan(child), not End T ≅ child; generation assumed; m = ±1 suffices because T is a two-term complex. Both ends of each path have equal non-None `canonicalKey`. The 25 split as 23 by their own edge-tested path (E-157, E-160, E-163) and 2 (c1 children 13 = child 5, key f7abe9; 15 = child 14, key b32eca) by key equality only. Closes the E-160 gap "paths not replayed". Conditional on the J = 0 premise; no claim of derived equivalence. The referee reproduced all three replays (pickles not rebuilt).

---

## E-167 — At n = 7, class 1, End(T) of the tilting complex, computed as a quiver with relations, is isomorphic (label-preserving, over the algebraic closure) to the next algebra on all 13 E-163 edges; the same holds at 8 of the 16 J != 0 failing steps (8 undecided, parallel arrows), so on those 8 the comparison does not see the J = 0 premise
*2026-10-09* · **`.venv/bin/python workshop/rounds/053/toolsmith_endt_run.py path13`** (needs `/tmp/tsm/c1.pkl` from `toolsmith_collect.py 7 1 20000 /tmp/tsm/c1.pkl 100`, 513 s; controls `toolsmith_endt_control.py gen|wrong|same`, output `toolsmith_endt_control_out.txt`) · *workshop round 053, toolsmith, refereed by maverick*

Scope: n = 7, class 1, the 13 edges of the E-163 path (child 14: `F1 F3 F1 F5 F4 R7 R1`; LNA/dual #9: `F7 R2 R1 F2 F7 R3`). Hom_K(T_i,T_j) exact over Q, relations by Groebner basis over arrow scalars plus radical-square corrections (4 edges need the correction); code independent of `mutation`, `reduction`, `tiltingPlus`. Discharges the E-161 caveat "End(T) matched to the child by Hom dimensions only" for these 13 edges. Arrows generate End(T) on 13 of 13 edges (per-edge radical-filtration check). Controls: replacing a binomial relation by one term rejected 22 of 22; coefficient doubling 10 of 22 (torus-cycle edges 10 of 10); wrong-algebra control rejects 411 of 411 genuinely different algebras but only at the dims filter, so it adds no power for relations. Not covered: label-preserving only; generation of K^b(proj) by T assumed (Okuyama-Rickard); class 2, the 3 E-160 paths, n = 8; the 8 undecided parallel-arrow failing steps (needs matrix-valued arrow identification). The referee reproduced path13, perturb and fail (about 2 s each); I re-ran path13.

---

## E-165 — Floating H-020 rules of window width 6..8 (330 rules) hold at one length each, 12 (w = 6, 7), 13 (w = 8): 0 failures in 43 116 filed applications; dropping only the anchored rules changes no orbit or verdict in 45 placements at n = 12, 13 in the reduced walk, but does in a rules-only walk
*2026-10-09* · **`.venv/bin/python workshop/rounds/051/theorist_rulelen.py 12 6,7,8 K 4`** (K = 0..3), **`... 13 8 K 8`**, **`workshop/rounds/051/theorist_ablate.py 13 4 5`**, rules-only contrast `workshop/rounds/050/skeptic_sensitivity.py` · *workshop round 051, theorist, refereed by skeptic*

Scope: H1: `lnaMoves.VERIFIED_MOVES` floating rules of width 6..8; 216 rules (w = 6, 7) at length 12 (16 812 applications), 114 rules (w = 8) at 13 (4 788), 82 of the 216 also at 13 (21 516, killed runs); 0 failures in 43 116 filed applications. `lengthsToCheck` covers w+1..w+4 (w <= 6), w+1..w+2 (w >= 7), so lengths 11 (w = 6), 10-11 (w = 7), 11-12 (w = 8) are unchecked, as are lengths above 13 and the 54 rules of width 9..11 beyond w+2. A spot check at one larger length, not length independence. H6: 45 placements of 7 cores at n = 12, 13, 20 000-row cap never hit; reduced walk (free, end edges, doubles): dropping the anchored rules changes no orbit identity or verdict; dropping the whole table changes the orbit at 2 placements (core `46`, n = 13, offsets 0, 4), no verdict. Rules-only walk (core `45`): dropping the anchored rules changes the orbit at n = 12 offsets 0, 4, 5 (verdict at 0, 5) and at n = 13 offsets 0, 5, 6 (verdict at 0, 6). The "verdict comes from free/edge/double moves" reading is F-032 and the finding "Which move does it matter" (FINDINGS.md); only the anchored-rules-only ablation is new. With E-159 every width except 9..11 has one check at length >= w+5.

---

## E-164 — At n = 10, `merges.py --depths 3 4 5` finds no link (depth <= 4 over all 122 members, depth 5 over 19; repeats E-032's completed depth 5); F-037, one of the two n = 10 merges, uses no J != 0 step on 5 of its 19 recorded paths (35 of 35 edges pass gate, `tiltingPlus` and key)
*2026-10-09* · **`.venv/bin/python workshop/rounds/051/experimentalist_f037replay.py`** (merges run: `merges.py 10 --depths 3 4 5 --witness --jobs 4 --checkpoint workshop/rounds/051/experimentalist_merges10.jsonl`, summary `experimentalist_merges10_summary.py`) · *workshop round 051, experimentalist, refereed by scholar*

Scope: n = 10, the 122 members of the 12 leftover orbits (default `merges.py` groups). The run produced no witness link (both recorded merges appear only at one-sided depth 6, group A, and 7, F-037; E-032), so `--witness` stays untested on a real link. Replay: the 5 F-037 paths 34504030 -> 50505000 (7 mutations each), every edge gate-admitted, J = 0 under `tiltingPlus` and key-keeping, ends on row [5,0,5,0,5,0,0,0] up to relabelling. New beyond F-037/E-033: `tiltingPlus` on those 35 edges. Not shown: that no n = 10 merge depends on a J != 0 step. The group-A merge (05040330 -> 33460000, 7 steps, E-033) is unreplayed (no path recorded; a depth-7 split search by the scholar finished 7 of 20 branches, no hit). `meetingPoints` intersects `quiverKey` (search.py:726), a labelled key, so it cannot recognise an LNA reached under another numbering; whether it missed a total-7 meeting is untested.

---

## E-163 — At n = 7, class 1, under the J = 0 premise, a depth-6 target ball (62 297 keys) joins c1 children 14 and 15 (key b32eca) to an LNA/dual by a replayed `tiltingPlus` path of total length 13 (7 + 6); with E-157 and E-160 all 25 E-151 failing children are joined (Hom-tested for the E-157 paths and this one; the three E-160 paths not)
*2026-10-09* · **see `workshop/rounds/051/toolsmith.md` (`toolsmith_tball.py`, `toolsmith_depth13.py`, `toolsmith_shards.sh`, `toolsmith_path13.py`; `toolsmith_logs.txt`)** · *workshop round 051, toolsmith, refereed by skeptic*

Scope: as E-160, n = 7, class 1; child ball depth 7, target ball (LNAs + duals) depth 6 (levels 12, 88, 320, 954, 3086, 11402, 46435); `canonicalKey` cap 720 and 5040 give the same 21 hit keys, all total 13 (none at 6 + 6 = 12). Path: child side `F1 F3 F1 F5 F4 R7 R1`, LNA/dual #9 side `F7 R2 R1 F2 F7 R3`; the skeptic replayed all 13 edges with the E-161 Hom(T,T[m]) test (all pass, Cartan matrices agree, ends have equal non-None keys); child 15 joins by key equality. Shard 11500:13800 never finished (can only hide more hits). Cap 5040 keys 16 of the 28 keyless depth-6 nodes; 12 stay keyless at any cap. Controls: c1 child 5 reproduces its 12 as 6 + 6; a second control (random length-13 walk) meets at 9 so is weak; none with minimum exactly 13. Conditional on the premise that J = 0 `tiltingPlus` steps are derived equivalences; 13 is not shown shortest; n = 8 not covered.

---

## E-162 — The H-017 Euler signature (signature of C + C^T) is a function of the Cartan matrix, hence constant on a derived class and blind to (cords, relations); as a separator from a quipu's Coxeter polynomial it acts on 2 LNAs at n = 10 (known, F-048) and 16 at n = 11 (not F-048 rows), n = 6..11
*2026-10-09* · **`.venv/bin/python workshop/rounds/050/maverick_sigpower.py`** and **`workshop/rounds/050/maverick_sixteen.py`** (names of the 16) · *workshop round 050, maverick, refereed by scholar*

Scope: all LNAs n = 6..11, hereditary quipus n = 6..11, the F-010 cospectral pair at n = 9; signature by floating eigenvalues (tol 1e-9); separation tested against every quipu sharing the LNA's Coxeter key at n = 9, 10, 11. No search, no n = 12. Result: the Euler form is congruent to C + C^T (Sylvester), and Cartan matrices change by congruence under derived equivalence (E-065, Ladkani), so the signature is a class invariant and cannot test H-017's "relations > cords" claim: **H-017 stays OPEN, status unchanged**. Among LNAs whose Coxeter polynomial equals a quipu's the signature differs for 0 (n = 6..9), 2 (n = 10, already F-048 rows) and 16 (n = 11, none an F-048 row; new count). It does not separate the F-010 pair (same signature (8,1,0)). The counts 262 and 2647 = 2631 + 16 with pos <= n-2 are E-065's. Not done: Smith form of C + C^T for the F-010 pair against E-154.
---

## E-161 — A Hom(T,T[m]) tilting test written without `tiltingPlus`, `perI` or the gate accepts every edge of the 40 printed E-157 paths (15 child, 25 parent; 324 F/R edges) and rejects all 25 failing J != 0 steps, at n = 7, classes 1, 2
*2026-10-09* · **`.venv/bin/python workshop/rounds/050/skeptic_replay.py`** (also `skeptic_tilt_selftest.py`, `skeptic_agree.py`, `skeptic_failsteps.py`; outputs `skeptic_replay_out.txt`, `skeptic_failsteps_out.txt`) · *workshop round 050, skeptic, refereed by experimentalist*

Scope: n = 7, classes 1, 2; E-151 walk rebuilt at 20 000 expansions. Test: T replaces P_v by (P_v -> sum of P_h over out-arrows of v); dim Hom_K(T_i, T_j[m]) for m = -1, 0, 1; passes iff m = +-1 vanish and the Cartan matrix of End(T) (dimension data, labelled) equals the child's. All 40 paths close (end keys equal); the 25 failing steps have Hom(T,T[-1]) of dimension 1 or 2 (consistent with E-128: Hom(T,T[-1]) = sum J_i) while their Cartan matrices stay congruent, which is why Cartan invariants alone never saw the failure. Controls: 200 J = 0 steps accepted; agrees with the gate and `tiltingPlus` on all 1081 step tests (n = 5, 6 LNA steps included). Caveats: generation by T assumed (Okuyama-Rickard); End(T) is matched to the child by Hom dimensions, not as a quiver with relations; relations of intermediate algebras trusted; R edges use op-duality; the test is Ladkani's criterion restated, so it adds code independence, not new information. Referee re-ran: all counts matched. This discharges the T10 (i) premise on these edges only: 19 children and 25 parents are derived equivalent to an LNA of their class; 5 misses and child 12 were not covered here (see E-160).
---

## E-160 — At n = 7 (classes 1, 2), under the J = 0 premise, a depth-7 child ball joins c1 child 12 (undecided in E-157) and 3 of the 5 E-157 misses to an LNA/dual by `tiltingPlus` paths of total length <= 12; c1 children 14, 15 (one key, b32eca) stay open at 12
*2026-10-09* · **see `workshop/rounds/050/toolsmith.md` (`toolsmith_depth7.py`, `toolsmith_shards.sh`, `toolsmith_path12.py`; merged log `toolsmith_depth7_logs.txt`)** · *workshop round 050, toolsmith, refereed by theorist*

Scope: as E-157, child ball extended to depth 7 against the depth-5 target ball (LNAs + duals), total horizon 12; nodes without a canonical key are expanded but never matched. c2 child 6 and c1 child 5 (c1 13 by key equality with 5, no path printed) are joined at total 12 (c1 5: run stopped at first hits, 6 900 of 18 034 frontier nodes); c1 child 12 at total 9 (4 + 5). With E-157, 23 of 25 children are joined; c1 14/15 (child ball 100 649 nodes, one unexpanded depth-6 node, 343 no-key depth-7 nodes) have no such path of length <= 12. Positive control at depth 7 passes (c2 child 0, target ball truncated to depth 4). `canonicalKey` returns None for parallel-arrow bundles needing more than 720 relabelings: child-side only (target balls to depth 5: 0 no-key nodes; c1 14 child ball: 30 at depths 1-6, 343 at depth 7; c1 child 12 ball: 11 of 153 depth-3, 100 of 659 depth-4 nodes); its docstring "no search has yet produced" is wrong (E-155 recorded 2 such nodes at n = 8). The premise is now independently checked for the E-157 paths (E-161) but the three new paths were not replayed by the skeptic's test. A control exercising the time-limit/no-key route is not built.
---

## E-159 — Floating H-020 rules of window width <= 5 hold at lengths w+5..11 (0 failures in 11 170 applications); core `45` has orbit sizes 2386, 1127, 4217, 4217, 1127, 2386, 447 by offset at n = 13
*2026-10-09* · **`.venv/bin/python workshop/rounds/049/theorist_rulelen.py`** and **`workshop/rounds/049/theorist_orbits45.py`** (output `theorist_orbits45.txt`) · *workshop round 049, theorist, refereed by skeptic*

Scope: `lnaMoves.VERIFIED_MOVES` floating rules of width <= 5 (30 of 414 rules): width <= 4 at lengths w+5..9 (516 applications), width <= 5 at lengths up to 11 (10 654), 0 failures. The 330 rules of width 6..8 beyond w+4 and widths 9..11 beyond w+2 are untested (needs lengths 12-13, overnight). Orbit sizes: reduced walk, core `45`, n = 13, 14; equal sizes pair offset o <-> n-8-o, offset 0 is the head and n-7 the tail; the interior-orbit point itself is already F-053. The statement list H1-H6 behind the rule table (length independence, spectator independence, completeness, one verdict across interior pairs, stabilisation shape, anchored rules see only the ends) is in `workshop/rounds/049/theorist.md`; only H1 was run, H2/H5/H6 not. Also there: a definition of "outside the derived class" (inside witness = tilting path back; an outside witness needs a derived invariant with a power control; none exists at n = 7).

---

## E-158 — At n = 7 classes 1 and 2 (key-guarded BFS, 20 000 expansions each, frontier not closed), E-151's 25 failing key-keepers lie on no seed-to-seed walk shorter than 15; 11 are leaves of the explored graph (unexpanded or pendant)
*2026-10-09* · **see `workshop/rounds/049/experimentalist.md` (scripts `experimentalist_blocks.py`, `experimentalist_pendant.py`; about 1 400 s of wall clock, checkpoints in /tmp were not kept)** · *workshop round 049, experimentalist, refereed by scholar*

Scope: n = 7, classes 1, 2; undirected shadow of the explored graph, so "walk" is not a tilting-reachable merge path; depth 8 closed, depth 9 54 percent (c1) and 85 percent (c2) unexplored. The 16 (c1) and 9 (c2) failing edges reproduce E-151; this graph has 80 922 / 79 097 key-kept edges (E-151's denominators exceed them by the 56 / 46 key-moving failures). c2: all 9 failing edges pendant (child unexpanded, so a cap artefact, not a dead end); c1: 14 of 16 in the biconnected block of the seeds, shortest seed-to-seed walk through any of them 15-18, 2 pendant. Shortest merge walk 4. The walk-length part follows from parent depth 7-8 and is not independent of E-151; the pendant/in-block split is largely a cap artefact. Not shown: that failing edges lie on no merge path in the unexplored part.

---

## E-157 — At n = 7 classes 1, 2, 19 of the 25 key-keeping, `tiltingPlus`-failing E-154 children are joined to an LNA of their class by a printed path of J = 0 `tiltingPlus` steps (length 6-11); their parents are too; 5 miss at 6 + 5 and 1 is undecided
*2026-10-09* · **see `workshop/rounds/049/toolsmith.md` (`toolsmith_collect.py`, `toolsmith_tiltpath.py`, `toolsmith_paths.py`; paths in `toolsmith_paths_logs.txt`)** · *workshop round 049, toolsmith, refereed by skeptic*

Scope: n = 7, key classes 1 (16 children) and 2 (9), E-151 walk rebuilt at 20 000 expansions; meet-in-the-middle with F steps and R steps (forward step on the opposite algebra, dualized back), child ball depth 6, target ball (LNAs and duals) depth 5. Result: c2 8 of 9, c1 11 of 16 hit (15 distinct keys; 15 paths printed and replayed); 5 miss at total 11 (c2 child 6; c1 children 5, 13, 14, 15); c1 child 12 undecided (depth 4, 5 unfinished). All 16 c1 and 9 c2 parents reach an LNA by their own paths (total 7-8). Positive control: random J = 0 walks of length 9 found 12/12, length 11 found 3/3 (c2). The F-only variant has no power (1/6 on its control), so round 046's miss (E-154) is consistent with its forward-only search. The skeptic replayed 7 paths (49 edges): gate, J = 0, `tiltingPlus`, key kept and Cartan congruence all hold. **Premise:** "in the class" means derived equivalent *given* that J = 0 plus `tiltingPlus` steps are derived equivalences; no independent test exists. The `tiltingPlus` and key filters never fire in the search (J = 0 is the active filter). A miss is a bound, not an out-of-class proof. n = 8 and E-147's own 13 + 9 steps not covered.

---

## E-156 — The 10 F-041 n = 8 merges have shortest witness length 6 (3 + 3) inside the key-guarded gate graph with duals (depth 3 per side); all 60 witness edges pass the gate, `tiltingPlus` and the key; `merges.py --witness` stores witness paths (opt-in)
*2026-10-09* · **`timeout 10m .venv/bin/python workshop/rounds/047/toolsmith_witness.py --all`** (about 25 s; output `workshop/rounds/047/toolsmith_witness.txt`; tests `tests/test_merges_witness.py`, `tests/test_merge_decisions.py`) · *workshop round 047, toolsmith, refereed by theorist*

Scope: n = 8; the 10 pairs left open by `lm.ALL_MOVES` (those of E-150); `search.meetingPoints(..., 3, alsoDual=True)`, i.e. key-guarded gate walks of depth <= 3 per side; one witness per pair. Not covered: n = 9, 10; `merges.py --witness` end to end (a `merges.py 9 --depths 3` run produced no link, so the filtering of `witnesses` in `main` is untested on a real link); paths outside the guarded graph. Every pair has meeting depth 3 + 3 = 6, so "depth <= 4" holds per side, not for the whole A-to-B path; no witness of total length <= 5 exists inside the key-guarded gate graph with duals (it says nothing about tilting paths outside that graph). All 6 x 10 = 60 edges are gate-admitted, J = 0 (`tiltingPlus`) and key-keeping. The B-half was replayed forward from B as the search recorded it; the edge traversed in the A-to-B route is its inverse, tested by an op-forward definition (30 of 30 J = 0), which is not an independent check of the E-149 reverse step. The ten witnesses have two shapes (relation deleted at the left end or the right end; dual runs mirror), matching E-150's reading that these are one local move. Adds little beyond E-150 and F-041 mathematically; new is the stored paths and the per-edge check along them. Code: `merges.py` gains `--witness` (record `witnesses` only when asked; defaults unchanged); new `tests/test_merges_witness.py`.

---

## E-155 — At n = 8 class 2, no key-kept edge among the 104 629 generated by E-096's depth-8 guarded walk fails `tiltingPlus` (the 2 failures are key-refused); depth 9 not run
*2026-10-09* · **`timeout 10m .venv/bin/python -u workshop/rounds/047/experimentalist_deepreplay.py 8 --class 2 --depth 8 --budget-sec 450 --ckpt /tmp/e47/c2.ckpt`** (run twice, resuming; about 780 s in all; output `workshop/rounds/047/experimentalist_deepreplay_out.txt`) · *workshop round 047, experimentalist, refereed by skeptic*

Scope: n = 8, key class index 2 (18 start algebras = LNAs + duals), guarded BFS to depth 8 only (frontier not closed, depth 9 not run), canonical-key dedup, one walk, one class. The walk reproduces E-096 (24 316 expansions, 63 221 distinct keyed algebras, 2 rejections). Of 104 631 gate-admitted edges, 104 629 keep the key and all are `tiltingPlus`-true; the 2 `tiltingPlus`-false edges both move the key and were not followed (paths (6,1,1,4,3,1,7,4) vertex 4 and (17,8,5,6,8,8,2,5) vertex 5, parent depth 7; the second not inspected beyond "key moved"). 0 gate-admitted `tiltingPlus` edges move the key. Split of the key-kept edges: 41 424 merge (child seen) and 63 205 tree; two depth-8 children have no canonical key (relabelling cap), are queued as new and never enter `seen`, so the tree count is at most 2 high and the merge count a lower bound. The referee re-ran slice 1 only (matches); slice 2 rests on the author's output and the E-096 count agreement. Does not contradict E-151 (n = 7 c1, c2 key-keeping failures at parent depth 7-8): different n and class, and 20 times E-151's n = 8 sample here show none. A depth-9 continuation (about 30 min or more per slice-set, checkpoint over 100 MB) would be an overnight job; not approved. The cheaper control, the same edge tally on n = 7 classes 1, 2 (where E-151's failures lie), is not done.

---

## E-154 — Cartan-congruence invariants cannot decide whether the 25 key-keeping, `tiltingPlus`-failing children of E-151 (n = 7 classes 1, 2) leave the derived class: all 66 + 91 LNA pairs inside those key classes already have an integral congruence P, and the 25 children have equal Smith/signature invariants
*2026-10-08* · **`timeout 10m .venv/bin/python workshop/rounds/046/skeptic_pairs.py 7 1 1 2`** (control; the child checks are `skeptic_collect.py`, `skeptic_inv.py`, `skeptic_iso.py`, `skeptic_iso12.py`, `skeptic_rebuild.py`, `skeptic_back.py` in the same directory) · *workshop round 046, skeptic, refereed by experimentalist*

Scope: n = 7 key classes 1 and 2 (12 and 14 distinct Cartan matrices); the E-151 walk rebuilt (16 and 9 distinct failing (parent, v), parents at depth 7-8, all J != 0); hand rebuild from arrows and relations of c2 9/9 and c1 8/8 (the other 8 c1 parents have parallel arrows, which the hand constructor rejects); 600 J = 0 controls at depth 0-4 only. n = 8 and the 13 + 9 E-147 steps were not matched one by one.

All 25 children have equal Smith forms of xC + C^T, of f(Phi), f(Phi)^2, equal signature and q mod m (m = 2..7) with their parent's class representative, and an explicit P in GL_7(Z) with P C_B P^T = C_A (not the step's own map R). **This is non-informative:** within each n = 7 key class every pair of LNA Cartan matrices (66 in c1, 91 in c2) already has such a P, and the class carries one signature, so these invariants cannot separate anything the key does not. No known out-of-class equal-key pair exists at n = 7 (key-coarser pairs start at n = 12, E-079), so the invariants' power against the relevant case is untested. A bounded J = 0 search from 9 children found no LNA, but four controls also missed, so it has no demonstrated power. Open (T10 i): whether the 25 children lie outside the class stays untested; it needs an invariant that is fine enough, or a derived-equivalence witness (a tilting path back).

---

## E-153 — One-step locality (L1) for all LNAs of length n = 4..10: of the n single mutations of an LNA exactly 2 give an LNA, and the changed relation starts lie in {v-2, v-1, v}
*2026-10-08* · **`timeout 10m .venv/bin/python workshop/rounds/046/theorist_locality.py 4 10`** (output `theorist_locality_4_10.txt`; which vertices: `theorist_whichv.py`) · *workshop round 046, theorist, refereed by maverick*

Scope: every LNA of length 4..10 (5, 14, 42, 132, 429, 1430, 4862 algebras), every vertex v and direction with `mutationIsPossibleAtVertex` true (48 620 events at n = 10); right and left pooled in the histogram. Reproduced by the referee for n <= 8. Computation, not a proof. It is the one-step half only: a k-step window is not implied, because intermediate algebras are not LNAs. Unexplained: the count of exactly 2 LNA results per LNA at every n (they occur at v = 1 and n, 2 and n-1, ...; counts 42, 14, 10, 10, 14, 42 at n = 7).

---

## E-152 — Bystanders and an interior overlapping pair `(8:3)(9:3)` (margin 2, one bystander `(t:m)`, m = 2..4, both sides; k <= 2 full sweep, k = 3 partial): only a bystander sharing >= 2 arrows (a run of three) lowers the overlap; `(8:3)(9:3)(10:4)` lowers it at k = 3 (not k = 2)
*2026-10-08* · **`timeout 10m .venv/bin/python workshop/rounds/045/theorist_bystander.py 2 2`; `... workshop/rounds/046/theorist_leftsweep.py 2 2 2 7`** (k = 3 and other pair shapes: `theorist_left_k3.txt`, `theorist_pairshapes_k3.txt`) · *workshop round 046, theorist, refereed by maverick*

Scope: pair `(8:3)(9:3)` with >= 6 empty vertices each side (three further shapes sampled at k = 3); margin 2 (mutations at vertices within 2 of the pattern); k <= 2: 21 of 21 right and 14 of 14 left placements sharing <= 1 arrow stay at overlap 2; k = 3: 10 right and 2 left such placements finished, inert (m = 3, g >= 2 and m = 4 not run at k = 3, cap). Runs of three: 5 of 5 tried reach overlap 0 or lower by k = 3 (right `(10:3)`, `(10:4)`; left `(7:3)`, `(6:4)`; `(8:4)(9:4)` + `(11:3)`); `(10:4)` and `(6:4)` do not lower at k = 2. Refines F-022's table (it already has the run-of-three and the 0/1-shared-arrow rows) with a gap/length sweep; not a new kind of statement. E-025 shows the naive version fails for long runs. Nothing for two bystanders, k > 3, margin > 2. H-010 stays SUPPORTED-as-stated and unproved (no proof; no counterexample).

---

## E-151 — On key-guarded BFS walks at n = 7 classes 1, 2 (20 000 expansions) 16 of 80 978 and 9 of 79 143 key-keeping steps fail `tiltingPlus` (parent depth 7-8; n = 8 c0, c1 at 1 200 expansions: none), so key preservation does not imply tilting; an added J = 0 check costs 8-11% of a step
*2026-10-08* · **`timeout 10m .venv/bin/python workshop/rounds/045/toolsmith_guardaudit.py 7 1 20000 A`; `... 7 2 20000 A`; `... 8 1 1200 A`; `... 7 1 2500 J`** · *workshop round 045, toolsmith, refereed by skeptic*

Scope: n = 7 classes 1, 2 (12 and 14 seed LNAs + duals), n = 8 classes 0, 1; BFS with canonical-key dedup, key-guarded, capped at 20 000 (n = 7) or 1 200 (n = 8) expansions; samples, not the library DFS and not whole classes. Step counts, not distinct steps (E-147: 13 / 9 distinct). Timings are single runs on one loaded machine; the ratio is the claim.

J = 0 coincides with `tiltingPlus` on all ~250 000 steps. The failing key-keepers appear first at parent depth 7-8 (c1 4 + 12, c2 6 + 3), none with a parent reached through an earlier failure (tallied; mode G, which does not expand failing steps, gives the same 16 on c1), which reconciles with E-086's 0 (that walk stopped at its first rejecting level, distance 5-7, before the E-087 rewrite fix). Cost: J 0.41 ms / `tiltingPlus` 0.35 ms per gate-admitted step at n = 7, 0.76 / 0.70 at n = 8, against 3.9 / 7.6 ms for mutation + reduction + key; the check refused 2 of 9 112 steps (n = 7 c1) and 0 of 4 827 (n = 8 c1), all ones the key guard also drops. Proposed placement: after the `mutationIsPossibleAtVertex` test in `search.mutationSearchDepthFirst`, behind a keyword `tiltingGuard = False`; blocked on promoting `tiltingPlus` (STEERING q3). Not shown: that the failing children leave the derived class (the docstring claims one class, not tilting); n = 8 beyond 1 200 expansions; the E-086 class-index mapping.

---

## E-150 — The 10 F-041 n = 8 merges (single two-arrow deletions, meeting depth 3 + 3) also meet in a tilting-only walk (gate + `tiltingPlus`, key guard off): all 2396 gate-admitted edges are J = 0 with the key kept; guarded depth-4 forward edges from LNAs are all J = 0 (n = 6, 7 full; n = 8 first 244 of 429 LNAs)
*2026-10-08* · **`timeout 10m .venv/bin/python -u workshop/rounds/045/experimentalist_t10b.py --depth 3`; `timeout 10m .venv/bin/python -u workshop/rounds/045/experimentalist_crosscheck.py`; `timeout 10m .venv/bin/python -u workshop/rounds/045/experimentalist_t10b_sweep.py 7 4 250`** · *workshop round 045, experimentalist, refereed by skeptic*

Scope: the 10 pairs left open by `lm.ALL_MOVES` (`free=False, edges=True, doubles=True`), depth 3 per side with relation duals; the sweep is forward-only from LNAs (n = 6: 42/42, n = 7: 132/132, n = 8: first 244 of 429, 250 s cap), edge counts summed over LNAs (56 692, not independent). Not covered: pipeline merges at depth 5-6, E-096-style deep walks, distance >= 5 (where E-147's J != 0 steps first appear), F-036 bridges, n = 9, non-LNA starts. On the dual side J is tested on the opposite algebra; its correspondence to a forward tilting step was not checked.

All 10 pairs meet in the guarded and the tilting-only walk at total 6, one meeting each; the library `search.meetingPoints(A, B, 3, alsoDual=True)` agrees with the author's BFS on 10 of 10 (same meeting keys, split (3, 3)). The tilting-only meeting is implied by the edge identity (gate = J = 0 = key kept on all 2396 edges), not an independent result. Control: depth 2 per side gives no meeting. Reading: F-041's n = 8 table holds for the tilting-only walk; no examined merge depends on a J != 0 step. This is the expected outcome given E-086 and says nothing about deep merges. Referee: minor revision, required items done (library cross-check on all 10, rewording, dual-side limit, sweep caveats).

---

## E-149 — The reverse tilting search of `toolsmith_n6meet.py` finds known forward paths of length 2, 3, 4 backward (12 of 12 each, at exactly depth k) in the n = 6 class-0 tilting-only graph; of 1500 forward edges 154 (10.3%) are lost in reverse, none to a filter: the same-vertex opposite step lands on a different algebra of the same key and arrow count
*2026-10-08* · **`timeout 10m .venv/bin/python -u workshop/rounds/043/toolsmith_revcontrol.py --diag --secs 30 --maxedges 1500`; `timeout 10m .venv/bin/python -u workshop/rounds/043/toolsmith_revcontrol.py --control --secs 40 --depth 2 --npaths 12` (also `--depth 3`, `--depth 4`)** · *workshop round 043, toolsmith, refereed by maverick*

Control: forward paths A -> B -> C (gate, `tiltingPlus`, key guard) of length k = 2, 3, 4 sampled from the forward parent lists (at most 3 backward chains per C; seed 0); the reverse search (opposite algebra of C, forward tilting steps) reaches A in 12 of 12 paths for each k, at depth k and never at k - 1. Diagnosis: over 1500 forward edges (first parent of each LNA-side node, side time-capped at 30 s, about 5.7k nodes) 1346 are recovered by mutating opposite(B) at the same vertex v, and 154 are lost: for every one of the 154 the same-vertex step is gate-admitted and gives A2 != A with the same arrow count and the same class key (A2 in the LNA BFS in 72), and no vertex w of opposite(B) gives A among gate-admitted mutations. Referee reproduced the diagnosis exactly (1346/154/+0/72). Limits: the search over w keeps the gate (`mutationIsPossibleAtVertex`) and swallows exceptions, so "no filter loses an edge" is established for `tiltingPlus`, illegal-relation and key guard only; the control paths are shallow (depth <= 4) while the lost edges were measured at depth 8-9, and 12 of 12 at k = 3, 4 has a few percent chance at a flat 10% loss, so the control shows shallow edges survive and does not show that deep E-136 hits are reachable in reverse; loss by depth was not tallied; every control path has a forward witness (no reverse-only meeting); the shape lead (6 or 7 arrows, zero path of length 3 or commutative square) is not in any saved output. Bears on E-144: the reverse column now has a control at depth >= 2, so the 3 h reverse job is no longer blocked by "no control", but its deep reach is unestablished. `--budget-hours` is implemented (exit 2).

---

## E-148 — At n = 8 (classes 0, 1, 2; 520 s cap) none of the 27 J != 0 steps found (25 distinct (C_A, v)) has the E-145 shape H1/H2, because every one has |out v| = 2 or |supp J| = 2; in class 1 Q's lowest term is x^3 for some steps, and at n = 7 class 1 the orbit relation e_i = F^s e_w is absent in 8 of 10 steps
*2026-10-08* · **`.venv/bin/python -u workshop/rounds/043/experimentalist_tally.py 8 1 1 --plan`; `timeout 10m .venv/bin/python -u workshop/rounds/043/experimentalist_tally.py 8 1 520` (cells n = 8 c0, c1, c2; n = 7 c0, c1; n = 6 c0 the same way)** · *workshop round 043, experimentalist, refereed by skeptic*

n = 6 c0 and n = 7 c0 reproduce E-145 (145 of 146 and 49 of 49 steps H1&H2; s = 1 gives c_2 = 0 in 56 and 49 of them, none with c_2 != 0 at s = 1). At n = 8: c0 20 steps, c1 7 records (5 distinct (C_A, v)), c2 none. Shapes (|out v|, |supp J|): c0 20 x (2, 1); c1 5 x (2, 1) and 2 x (1, 2). So the reduction of E-145 is vacuous in the explored prefix: s and c_2 are undefined there by the script's definition (w, i single), not by a theorem, and the (1, 2) shape might admit a two-i generalisation. In class 1 Q != 0 in all 7 records (consistent with E-142) and its lowest term is x^3 in 5 records (coefficient 1 in 4, 2 in 1); that count is by record, not by distinct step, and the 7 steps were not saved. First record of a lowest-degree-3 Q (E-143, E-145 state x^2). Correction to E-145: at n = 7 c1 (F of order 12) e_i is not in the F-orbit of e_w in 8 of 10 steps (window |s| <= 8 covers every residue mod 12), so "never absent" held only for n = 6, 7 c0; the distinct-Z count for these 8 was not reported. Limits: all six runs hit the cap (depth 7-9, 2.4-4.7k algebras per cell); E-140 found 192 steps at n = 8 c0 with a longer guard-off walk, so 20 is a shallow sample; "x^2 is not a law across n" is established only for the n = 8 c1 prefix. Referee re-ran n = 8 c1 at 150 s and got the same tallies. The guard-off `off` mode is untested.

---

## E-147 — Gate-admitted J != 0 steps that keep the class key exist inside the n = 7 LNA key classes 1 and 2 (13 and 9 of 67 and 64 distinct steps; D = 0), so E-142's "none keeps the key" does not extend to n = 7 c1, c2; in those classes the orbit relation e_i = F^s e_w fails on most H1/H2 steps; class 0 of n = 6, 7 shows no c_2 != 0
*2026-10-08* · **`timeout 10m .venv/bin/python -u workshop/rounds/043/skeptic_c2.py 7 1 2 500 30 guard` (and `7 2 3 500 30 guard`; `6 0 100 540 14` guard off; `tguard` adds the `tiltingPlus` filter); `timeout 10m .venv/bin/python workshop/rounds/043/skeptic_zero.py workshop/rounds/043/skeptic_zero_n7c2.pkl` (30 s)** · *workshop round 043, skeptic, refereed by theorist*

Independent of `theorist_*.py`. Class 0: n = 6 (316 distinct J != 0 steps), n = 7 (about 300): every step has H1/H2, an orbit relation (s = 1 or -2 mod 8 at n = 6; s = 1 or 3 at n = 7) and D(x) = det(xC_B + C_B^T) - det(xC_A + C_A^T) with lowest term x^2, coefficient 1; so E-145's observation reproduces and no c_2 != 0 occurs in class 0. Classes 1 and 2 at n = 7 (key-guarded walks from the class LNAs, 500 s, depth <= 30; classes indexed by (size, key) order, sizes 8, 12, 14, 58, 64, 108): 67 and 64 distinct J != 0 steps, of which **13 and 9 have D = 0** (12 and 9 strict H1/H2), still present when the walk is also restricted to `tiltingPlus` steps. Child key computed on the child; the referee reproduced the counts exactly and rebuilt the four pickled class-2 steps from arrows and relations: gate True, `tiltingPlus` False, Cartan matrices incongruent, key(parent) = key(child) = (1,1,0,-2,-2,0,1,1), dim 22 -> 17 or 19 -> 15. The parents are walk descendants, not LNAs, and every J != 0 step fails `tiltingPlus`, so a key-preserving step says nothing about derived equivalence: the key guard is not evidence for H-015 off J = 0 steps. Orbit relation: absent for 44 of 66 H1/H2 steps in class 1 and 52 of 61 in class 2 (numerical search |s| <= 40; the 9 class-2 D = 0 steps have s = 10; lowest term there x^3); on random acyclic parents (m = 5, 6, 7, not LNA walks) c_2 != 0 occurs with the orbit relation holding but the key moves. Limits: the class-1 D = 0 steps rest on one script (the pickle does not rebuild by hand; parallel arrows); the E-142 command was not re-run at a matched 500 s budget, so "E-142's two (c1) and zero (c2) steps were a depth/time artefact" is an inference; the class indices were not checked against E-142's numbering; the random-parent runs and tguard counts were not re-run by the referee. Consequence: E-140's and E-143's law "J != 0 moves the key" is false at n = 7 c1, c2 on walk descendants, not only on general parents; E-142's c1, c2 cells are non-vacuous.

---

## E-146 — At n = 12 the S-1 K-threshold law holds: the lone-3 key class (3,5)/(5,3) has 2746 LNAs in one move orbit, its K >= 4 free ends go to one n = 11 key class and its K >= 3 ends to two (136 + 66); the single-3 key table gives first failures K0 = 3 at n = 11, K0 = 4 at n = 13 and predicts K0 = 5 at n = 15 (not run)
*2026-10-08* · **`.venv/bin/python workshop/rounds/042/maverick_n12.py --plan` (1 s); `for i in 0 1; do timeout 10m .venv/bin/python workshop/rounds/042/maverick_n12.py scan $i 2 & done; wait` (59 s each); `timeout 10m .venv/bin/python workshop/rounds/042/maverick_n12.py ends` (about 5 s); `.venv/bin/python workshop/rounds/042/maverick_single.py`** · *workshop round 042, maverick, refereed by toolsmith*

Full key scan of all 58 786 n = 12 rows. Key class of the lone 3 at (3,5)/(5,3): 2746 LNAs, one move orbit (the orbit is a lower bound for the derived class, not the class). Free ends with K >= 4 (60: 42 at K = 4, 18 at K = 5) delete to one n = 11 key class; the 202 K = 3 ends to two (136 + 66), the witness being the lone 3 itself (head deletion gives (2,5), tail (3,4)). Second class, lone 3 at (4,4): 1266 LNAs (orbits 760 + 506), no failure even at K >= 3 (a single self-mirror point, so it cannot show the h != K failure). Single-3 key table (`maverick_single.py`, label block fixed: the E-117 dicts are keyed by length n - 2 rows): minimal n where a single 3 with h != K both >= K0 splits: K0 = 3 at 11, K0 = 4 at 13, K0 = 5 at 15 (5,6). Referee reproduced every n = 12 number. Limits stated by the referee: images are compared by key only; "no move leaves the class" was asserted, not counted by the script; the K0 = 5 -> n = 15 line rests on the single-3 table alone (not run at class level); "K >= 4: one class" is one key; the n = 13 failure of E-141 is an orbit-level split inside the 4349-orbit (110/64), so it is not "needing two orbits"; `ends` takes about 5 s, not 1 min. Closes the n = 12 half left open in E-141.

---

## E-145 — On LNA walks Q(x) = x(adj S_ii - adj S_wi - adj S_iw) exactly under two shape hypotheses (H1, H2), and its x^2 coefficient is 1 iff c_2 = 0 when F e_w = e_i (proved); the orbit relation e_i = F^s e_w (s = 1 or -2) and the remaining cases are observed only
*2026-10-08* · **`timeout 10m .venv/bin/python workshop/rounds/041/theorist_dump.py 6 0 520 /tmp/n6.pkl` then `.venv/bin/python workshop/rounds/042/theorist_reduce.py /tmp/n6.pkl` and `theorist_lemma.py`; n = 7 with `theorist_dump.py 7 0 520`; guard off `theorist_dump_off.py 6 0 520 /tmp/n6off.pkl 10`; other scripts in `workshop/rounds/042/theorist_*.py`** · *workshop round 042, theorist, refereed by experimentalist*

Setting as E-138/E-143: C' = rC_A r^T, C_B = C' + E_vi, J = e_i. (P1, proved) If C'e_v = e_v (H1) and the v-row of C' is u = e_w - e_i off the diagonal (H2), the Schur complement gives Q(x) = x(adj S_ii - adj S_wi - adj S_iw), S = xZ + Z^T, Z = C_A on V \ v; checked against the library's C_B on every in-scope step. In Euler-form moments c_k = chi(S_w, F^k S_w) of the simple S_w under F = -Coxeter(Z): c_{-k} = c_{k-1} (Serre), and "lowest term x^2 with coefficient 1" is B_0 = 0, B_1 = 1. (P2, proved) If F e_w = e_i, then B_0 = 0 for free and B_1 = 1 + c_2, so Q = x^2 + O(x^3) iff c_2 = 0, which holds whenever F e_i = -e_m. Observed only: H1, H2 are not derived from the gate; e_i = F^s e_w holds for s = 1 or -2 in all steps with H1, H2 (n = 6: 702 of 752 J != 0 steps in the referee's run, 176 s = 1; n = 7: 120/120; guard-off n = 6: 82/82), with c_2 = 0 in the s = 1 cases only observed (termwise vanishing in 125-130 of about 171, cancellation in 46), and no argument for s = -2 (540 steps at n = 6). 50 off-shape steps (u = e_a + e_b - e_i, or H1 fails) also have lowest term x^2. Random unitriangular Z with Y_wi = 1 give B_1 anywhere in -37..13, so the identity is not a matrix identity of Z: it needs realisability, which is the open part. The referee reproduced the structure exactly at n = 6, 7 and the guard-off set; counts differ by about 4% because the walks are time-capped; n = 8 not run. The title's "exactly when" is proved for s = 1 only. Predecessors: E-143 (observed), E-138, E-142.

---

## E-144 — The `--tilting-only` meet at n = 6 now has a positive control and closure flags; none of the 16 E-136 hits shares a key with the tilting-only LNA side, forward or reverse, but no BFS closed, so it is a bounded miss; E-139's hit sides (323-501) were a 12 s cap
*2026-10-08* · **`timeout 10m .venv/bin/python -u workshop/rounds/041/toolsmith_n6meet.py --plan --tilting-only --control --revcontrol --reverse --hits 0,1` (about 2-3 min); other options `--hits`, `--budget-hours` (exit 2); full outputs in `workshop/rounds/041/toolsmith_*.txt`** · *workshop round 041, toolsmith, refereed by maverick*

Positive control: a tilting-only LNA node z at depth 2 with two tilting parents (p2 not in BFS(p1)); BFS from each parent shares z (shared 336 to 679 keys; the referee got 347). The control meets at depth 1 from each start, whereas the E-136 meeting was depth 2 against depth 11, so it shows the code finds a meet, not one that deep. All 16 hits, forward and reverse (hit-side cap 40 s; hit 0 also at 240 s: 5 356 forward, 5 911 reverse): 0 shared keys; no BFS closed. Reverse search: opposite algebras, J = 0 steps only; `--revcontrol` recovers 2 208 of 2 491 LNA-side edges (88.6%), so about 12% of edges are not inverted and a reverse miss is weak; the reverse column has NO positive control. The referee re-ran hits 0 and 1 only; the other 14 rest on the saved files. Limits: bounded miss, neither supports nor refutes "the hits lie in the LNA class". A 3 h job (hits 0, 4, 13 with `--reverse`) is sized but NOT added to `OVERNIGHT.md`: a reverse positive control first.

---

## E-143 — "Gate-admitted J_i != 0 implies the child's Coxeter polynomial differs" is false for general parents (4-vertex counterexample, non-LNA key); on LNA-class walks the difference Q(x) has lowest term exactly x^2 (n = 6, 7), observed not proved
*2026-10-08* · **`.venv/bin/python workshop/rounds/041/theorist_example.py` (2 s); `theorist_diffpoly.py`, `theorist_d1.py` on the pkl dumps from `theorist_dump.py 6 0 100 ...` and `... 7 0 450 ...`; `timeout 10m .venv/bin/python workshop/rounds/041/theorist_random.py 6 150 3`** · *workshop round 041, theorist, refereed by scholar*

(N) n = 4, arrows 1->2, 1->3, 2->3, 2->4, 3->4, relation (1-2-3-4) = (1-3-4), v = 3: gate-admitted, J_1 = 1, child (1->2, two 2->4, 4->3, relation (second 2->4)(4->3) = 0) has the same Coxeter polynomial x^4 - x^3 - 3x^2 - x + 1; the referee checked both Cartan matrices by hand and the determinant polynomials in sympy (child built by library output, not rebuilt by hand). The parent's key is NOT an LNA key, so this does not touch the E-140 walk law, which concerns LNA-class walks. (P) with E-138 taken as given: the key guard passes iff R(x) = det(xC_B + C_B^T)/det(xC' + C'^T) is identically 1; for J = e_i, R(0) = R(infinity) = 1 and R(x) = R(1/x), so x = 0, infinity and the x^1 (trace) coefficient give no obstruction (the x^1 coefficient change is 0 on all 156 walk steps with J = e_i). (M) no proof from C' alone: random unitriangular C with key-preserving single-entry perturbations exist (n = 4: 6 of 3 192; n = 5: 67 of 99 914; n = 6: 6 of 57 454; n = 7: 0 of 26 984), not shown realisable. (W) walks: all J != 0 steps have J = e_i of dimension 1 (n = 6: 45 steps; n = 7: 111); Q(x) = det(xC_B + C_B^T) - det(xC' + C'^T) has lowest degree 2, coefficient 1 (x^2(1+2x+x^2), x^2(1+x+x^2) at n = 6; x^2(1+x+x^2+x^3) at n = 7); the n = 7 row is conditional on E-138 (the C_B = C' + H check was run at n = 6 only). (L) random parents (seed 3): same-key J != 0 steps have non-LNA parent keys (n = 4: 9 of 213; n = 5: 24 of 516; n = 6: 19 of 522); the 59 n = 6 steps from LNA-key parents all change the key. Open: why Q's lowest coefficient is 1 on walks; whether the n = 4 pair is tilting-equivalent (`theorist_bfs4.py` did not finish).

---

## E-142 — With the key guard off, none of 278 gate-admitted J_i != 0 steps reached at n = 6, 7, 8 (classes 0, 1, 2; 5 of 9 cells non-vacuous) has a child with the class key; a random-algebra control shows the test can say yes
*2026-10-08* · **`timeout 10m .venv/bin/python -u workshop/rounds/041/experimentalist_keyoff.py 8 1 480 99` (args n class budget maxdepth [off]); `timeout 5m .venv/bin/python workshop/rounds/041/experimentalist_control.py 6 1 60`** · *workshop round 041, experimentalist, refereed by skeptic*

Guarded walks (150 s at n = 6, 7; 480 s at n = 8), child key computed on the reduced child, tested not filtered. J != 0 steps: n = 6 c0 147, n = 7 c0 49, c1 2, n = 8 c0 59, c1 21 (sum 278; the submission's "282" was a miscount); 0 keep the class key. Cells n = 6 c1, c2, n = 7 c2, n = 8 c2 reached no J != 0 step (vacuous). Guard-off expansions (n = 6 c0 depth 10: 316 J != 0 steps; n = 7 c0 depth 6: 26; c1: 4; n = 5 and n = 6 c1, c3: none) also found none; there the parent of every J != 0 step had the class key. Control: random acyclic algebras on 6 vertices (28 813): 1 264 J != 0 steps, 55 with child key = parent key (referee: 53 of 1 228 in a 61 s re-run); the parents are not LNAs, children not checked for derived equivalence. Small increment over E-140 (c0 only): classes 1 and 2 and n = 7 c1. "Every child is another LNA key" is supported only by the printed n = 6 examples and the n = 7 c1 key. No LNA-parent control found.

---

## E-141 — At n = 13 the key class of the lone 3 at (4,5)/(5,4) holds 5023 LNAs in two move orbits (4349 + 674); both lone 3s lie in the 4349-orbit, whose 174 free ends with K >= 4 land in two different n = 12 key classes (110 and 64), so "K >= 4 transports" fails at n = 13 at the length E-135 predicted
*2026-10-07* · **`.venv/bin/python workshop/rounds/039/maverick_n13.py 2000` (2 s); `for i in 0 1 2 3; do timeout 10m .venv/bin/python workshop/rounds/039/maverick_n13class.py $i 4 & done; wait` (4 shards, about 5 min each); `.venv/bin/python workshop/rounds/039/maverick_n13ends.py orbits` (5 s)** · *workshop round 039, maverick, refereed by skeptic*

Full scan of the 208012 n = 13 rows: key K13 = (1,1,0,-1,-2,-3,-4,-4,-3,-2,-1,0,1,1) is shared by 5023 LNAs. Union-find of rule table, free stripping, edge moves and double mutations inside the class gives orbits 4349 and 674 (0 moves leave the class). The lone 3 at h = 4 (K = 5) and h = 5 (K = 4) are in the 4349-orbit. Its K >= 4 free ends by (K, image): (4, A) 76, (4, B) 64, (5, A) 34; the 674-orbit adds (4, B) 2. Smallest witness `0000300000000`: head deletion gives (3,5) = B, tail deletion (4,4) = A, with different Coxeter keys. The referee reproduced the n = 13 outputs from the saved shards (not the 4 x 5 min scan). **Limits.** Images are compared by Coxeter key (no E-117 labels at n = 12); the orbits are lower bounds for the derived class; no forward move acts on a lone 3, so (4,5) and (5,4) are joined only by backward moves from other rows, and the submission does not say which; the n = 12 half (K >= 4 holds) and n = 15 were not run. Confirms the key-level prediction of E-135 at the orbit level; E-120 had K >= 4 at n = 11.

---

## E-140 — On n = 8 c0 (7852 expansions, 574 s) all 192 steps with `J_i != 0` (229 rows, including all 9 with `d_i >= 3`) have a child whose Coxeter key differs from the class key; at n = 6, 7 class 0 the 123 `H != 0` steps also all fail; `out(i) = 3` is not forced by the gate (7-vertex hand algebra with d = 3, dim J = 1, out(i) = 2)
*2026-10-07* · **`timeout 10m .venv/bin/python workshop/rounds/039/theorist_d3walk.py 8 0 570 12000 workshop/rounds/039/theorist_d3walk_n8c0.pkl` (574 s, load-dependent), then `.venv/bin/python workshop/rounds/039/theorist_d3rows.py workshop/rounds/039/theorist_d3walk_n8c0.pkl` (2 s), `... theorist_out2.py` (10 s), `timeout 10m .venv/bin/python workshop/rounds/039/theorist_guard.py 6 0 100`** · *workshop round 039, theorist, refereed by experimentalist*

E-131/E-133/E-137 tabulate (d_i, J_i) at gate-admitted vertices of *visited* algebras; this adds the column "does the child of that step keep the class key". Rows (d >= 3, J = 0) 121, all pass; (d >= 3, J != 0) 9, all fail; (d = 2, J != 0) 220, all fail. So E-131's d = 2 and E-137's out(i) = 3 describe parents of refused steps, not a property of the class; this closes E-136's caveat about unguarded visited vertices for n = 8 c0. Hand algebra (`theorist_out2.py`): arrows 1->2, 1->3, 2->4, 2->5, 4->6, 5->6, 3->6, 6->7, relation 1-2-4-6-7 = 1-3-6-7: gate-admitted at v = 6, d_1 = 3, dim J_1 = 1, out(1) = 2, key not an LNA key. Determinant lemma form of E-138: `det M_B/det M' = R(x)`, `det C_B/det C' = 1 + t`, the key guard passes iff `R(x) = 1 + t` (a restatement of equal Coxeter polynomials given t = 0, not a new test); checked at x = 2, 3, 5 on 123 steps at n = 6, 7, `det C_B = det C_A = 1` throughout, so the determinant alone never rules a step out. **Limits** (referee). "Every" holds for n = 6, 7, 8 class 0 only (c1, c2, n = 9 not run); the referee re-read the saved pkl and re-ran the n = 6 guard (67 steps with H != 0 against the claimed 65: the cap is time-based; 0 pass either way) but not the 574 s walk or n = 7; 121 d >= 3, J = 0 rows here against 119 + 16 in E-137 (different caps, 7852 against 8465 expansions); E-137 claimed out(i) = 3 as necessary in the sample, never as forced by the gate, so the hand algebra refutes a stronger claim than the record made; the mechanism (born versus inherited J_i, row 7798 kernel element) is a plausibility argument, not machine-checked.

---

## E-139 — E-136's meeting path is not a tilting path: the LNA -> M path (11 steps) passes `tiltingPlus` and Cartan congruence at every step, but the first step of hit -> M (hits 0, 5, 11) is gate-admitted and Coxeter-key-preserving and fails both (kernel dim 2 at i = 1); with non-tilting steps removed none of the 16 hits meets the LNA side in the time run
*2026-10-07* · **`timeout 10m .venv/bin/python -u workshop/rounds/039/skeptic_n6path.py 120 20 0,5,11` (about 4 min) and `timeout 10m .venv/bin/python -u workshop/rounds/039/skeptic_n6tilt.py 150 12 0` (about 9 min)** · *workshop round 039, skeptic, refereed by experimentalist*

Replay of the E-136 meeting at n = 6: 16 shared keys (hit depth 2 / LNA depth 11 first). Hit step 1 at v = 2 has gate True, key kept, `tiltingPlus` False, Cartan congruence False; step 2 is tilting. Tilting-only BFS: LNA side 27 518 algebras (150 s cap, not closed), hit side 323-501 in 12 s, 0 shared for every hit. The referee reproduced the replay table and 16 shared keys, and read the saved tilting-only output (did not re-run it). **Reading.** E-136's "lie in the LNA derived class" is supported only through a non-tilting step; a non-tilting step can still land in the class, so the meeting is *unsupported, not refuted*, and the 16 hits are not shown to be outside the class (bounded miss). H-015 was tested only on parents reached by guarded walks from LNAs (E-086); here is a gate-admitted, key-preserving, non-tilting step at a parent off every such walk. Whether the Coxeter guard as such admits that step: the script prints `coxkey-pres = True`. **Limits** (referee): no positive control in the tilting-only run (M's key in the tilting-only LNA side, absent from the hit side) and no closed flag for the hit side; hits 1-4, 6-10, 12-15 were not path-replayed (J != 0 at v = 2 by construction); LNA-side J != 0 rows were not vetted with `tiltingPlus`; E-123/E-130/E-095 already give "J != 0 iff not tilting", E-136's Limits already say no step was checked with `tiltingPlus`.

---

## E-138 — Cartan defect of a silting mutation: for acyclic A, loopless v, `C_B = r C_A r^T + H` with `H_{v i} = dim J_i` and every other entry 0; no derived-class invariant is known to bound `d_i` (it is a Cartan entry of the pair (A, v)), and nothing in Aihara-Iyama as summarised forbids `J_i != 0` with `d_i >= 3`
*2026-10-07* · **`.venv/bin/python workshop/rounds/038/scholar_cartan_defect.py` (1 s); referee's walk check `.venv/bin/python workshop/rounds/038/experimentalist_review_cartan.py 6 0 60` and `... 7 0 150`** · *workshop round 038, scholar, refereed by experimentalist*

Three hand algebras (E-134's two fans, E-080's square): the defect `C_B - r C_A r^T` is a single entry at row v, column i equal to `dim J_i`. The referee tested it on 28 000 steps of the key-preserving guarded walk at n = 6 and n = 7 (class 0; 60 steps with `H != 0`, 0 failures; plain congruence fails on exactly those 60). Statement of (1): `d_i = (C_A)_{iv}` is not a class invariant (derived equivalence fixes `C_A` only up to Z-congruence), and no local literature note bounds `d_i` or the out-degree by one. **Limits.** `H` is read from the repo's `perI` kernel, the same J the gate uses, so this checks consistency with the repo's J, not an independent `End(T)` computation; the derivation (Euler form `r C_A r^T` in K_0 plus `Hom(T,T[-1]) = sum J_i`, E-130) is a sketch; acyclic only; the Aihara-Iyama numbering (2.31 as Prop or Thm) is UNVERIFIED (read through the local note). **Not new as an observation:** E-095 records the same discrepancy (row k off-diagonal, `X - Y = -dim ker g_i`, sign opposite to this `+H`) on 807 non-tilting steps, and E-129 at (v, i) with `J_i != 0` for out-degree >= 3; new is the closed formula with its K_0 derivation. *[Round 055 correction, E-171: AI 2.31 and 2.32 are Theorems, numbering verified against the LaTeX.]*

---

## E-137 — On the n = 8 class-0 capped walk, `J_i != 0` with `d_i >= 3` occurs in 9 rows over 5 algebras (ids; dim A 47, 47, 64, 64, 75), all with out-degree(i) = 3 and `dim J_i = 1`; two of them (3, 1) with three distinct out-targets and no parallel arrow
*2026-10-07* · **`timeout 10m .venv/bin/python workshop/rounds/038/experimentalist_d3table.py 8 0 560 12000 workshop/rounds/038/experimentalist_d3table_n8c0.pkl` from the repository root (it opens `workshop/rounds/033/experimentalist_bothdie.py` by relative path), then `.venv/bin/python workshop/rounds/038/experimentalist_d3tab.py <pkl>`** · *workshop round 038, experimentalist, refereed by theorist*

Walk stopped by the 560 s cap at 8 465 expansions; 378 rows with `J_i != 0` or `d_i >= 3` of 56 261. (d, dim J): (2,1) 234, (3,1) 2, (4,1) 4, (5,1) 3, (3,0) 119, (4,0) 16. The referee's rerun reproduces every `d >= 3` cell exactly (9 rows, 5 algebras, out(i) = 3); only the `d = 2` counts move with the time cap (239 vs 234). Among `J_i != 0` rows out-degree(i) = 3 is the only tabulated invariant that separates `d >= 3` from `d = 2`: necessary in this sample, not sufficient (8 to 10 of the `d = 2` rows also have out(i) = 3; P(d >= 3 | J != 0, out(i) = 3) is 9 of 17 to 19). It is not a bound on `d`: the 135 rows with `d >= 3` and `J_i = 0` have out(i) from 1 to 7. The two new (3,1) rows (expansions 7798, 7810, v = 7, i = 5, out targets {1,3,4}) show that "`d >= 3` at `J_i != 0` needs parallel arrows" (E-133's setting) is false, and that d = 3 with `J != 0` occurs on a walk (E-134's hand example is off-walk by key). **Limits.** All 9 rows lie in the last two BFS levels of a capped walk (effective independent n about 5); distinctness of the 5 algebras is by id, not isomorphism; E-133's mechanism (`p1 b = p2 b` on a single non-parallel out-arrow) does not cover the two new rows and no mechanism is offered; counts for `d = 2` are load-dependent. Per-row table: `experimentalist_d3table_n8c0.pkl`, aggregates `experimentalist_d3tab.txt`.

---

## E-136 — The 16 gate-admitted n = 6 fans of E-134 with an LNA key all meet an LNA in the key-preserving forward mutation graph (25 shared algebras in the author's run, 27 in the referee's; none a `None` key), so E-134's "no LNA reached" was a bounded miss; the four n = 6 LNA key classes (2, 24, 26, 32 LNAs) do not close by BFS in 240 s each
*(Round 039: E-139 shows the meeting runs through a gate-admitted, key-preserving, non-tilting step, so "lie in the LNA class" is unsupported, not refuted.)*
*2026-10-07* · **`timeout 10m .venv/bin/python workshop/rounds/038/toolsmith_n6meet.py 160` (about 9 min, time-capped, counts drift); `... toolsmith_n6close.py --plan 240 --only <idx>` (4 min each); `... toolsmith_single.py` and `.venv/bin/python -m pytest -q tests/test_toolsmith_single.py`** · *workshop round 038, toolsmith, refereed by skeptic*

All 16 fans have the key of the 2-LNA class (idx 0). A forward key-preserving BFS from the two LNAs (about 30 000 algebras) and one from each hit (about 850) intersect in the same 25 canonical keys for every hit; no hit lies in the LNA-side set. Derived equivalence of a hit to an LNA is therefore conditional on every step of both walks being a derived equivalence, which rests on the Coxeter-key guard (H-015, SUPPORTED, not a theorem; the gate alone is unsound, E-086) and not on the gate; reversibility of a step is not needed for the class claim, but "on a walk from an LNA" is not shown (0 of 16). So on the guarded n = 6 graph the algebras with `(d, dim J)` = (3,1), (3,2), (4,*), ... belong to the LNA derived class (class 0: (2,1) 107 rows on forward walks from the LNAs, `d <= 2` there, as E-131; hit side up to (6,2)); E-131's `d = 2` is a statement about forward walks from LNAs, not about the class. Classes idx 1-3 show no `J != 0` at all. n = 6 closure ratios (class 0 1.9-2.0, others 1.15-1.5 under a time cap) give no verdict, restating E-132. The `maverick_single.py` label crash (E-135) is fixed in `toolsmith_single.py` (label dicts are keyed by rows of length n-2); the n = 10 lone-3 labels reproduce E-135 (I1 = {(4,2), (2,4)}, I2 = {(3,3)}). **Limits.** No step was independently checked with `tiltingPlus`/Ladkani 2.3(c); the E-087 rewrite-normal-form caveat is untested on these n = 6 walks; the meet script's BFS has no `None` guard (the referee verified the 25 shared keys exclude `None`); the 25 keys are not printed; "(d, J) over visited algebras" counts gate-admitted vertices the guard might refuse. Supersedes in part E-134 (its bounded BFS reached no LNA).

---

## E-135 — In the failing n = 11 class of E-120 the image is still a function of (K, mirrored word) with head ends read by `mirrorRow` (94 ends, 47 keys, 0 conflicts); the I1/I2 split fits "stripped core is a lone `3` or `7` with free run K_eff = 3"; the key of a lone relation depends on the unordered pair {h, K}, which predicts (key level only) that "K >= K0 holds" first fails at n = 11, 13, 15 for K0 = 3, 4, 5
*2026-10-06* · **`.venv/bin/python workshop/rounds/037/maverick_endtable_mirror.py` (about 90 s) and `.venv/bin/python workshop/rounds/037/maverick_single.py` (its last block, the n = 10 E-117 label check, crashes with a KeyError as shipped: not reproduced)** · *workshop round 037, maverick, refereed by experimentalist*

Reproduced by the referee: 94 end deletions, 47 (K, word) keys, 0 with two images, head and tail never disagree; E-127's 12 same-core words become 8 once head ends use `mirrorRow` (the other four were digit-reversal artefacts). Dropping length-2 relations (free) and measuring the free run K_eff gives 12 keys, 0 conflicts: I1 exactly when the stripped core is one relation `3` or `7` with K_eff = 3; everything else I2. This is a fit to one class (8 of the 12 keys are single cases), not a rule; "last letter 3" has 5 exceptions among 21 words at K = 3 and one outside. Lone-relation keys by (h, K) for a = 3, 4, 7, n = 9..12 depend only on {h, K}; the first failing n per K0 (11, 13, 15) is computed from keys only, so it says the image keys differ, not that the classes differ. No orbit check, n = 12 and n = 13 not run; no rule-table derivation (no lone-3 move in `VERIFIED_MOVES`, not proved). Correction to E-127: its "82 ends" is a miscount; its own per-orbit numbers sum to 94 (38 + 9 per side), as here. Open: orbit check of the lone 3 at (4,5), (5,4) at n = 13; n = 12 after `--plan`; non-lone cores and K = 2 failures; "delete from the shorter side" is argued for lone relations only.

---

## E-134 — The gate does not force d_i = 2 at J_i != 0: a 6-vertex algebra (1 -> {2,3,4} -> 5 -> 6, commutation 1-2-5-6 = 1-3-5-6, v = 5) is gate-admitted with (d_1, dim J_1) = (3, 1), but its Coxeter key is not an n = 6 LNA key, so it is on no walk; of 183 gate-admitted n = 6 fans with d >= 3 and J != 0, 167 have no LNA key, 16 do, and a bounded BFS (about 230 algebras each) from those 16 reaches no LNA
*(Round 038: the "no LNA reached" part is superseded by E-136 -- all 16 meet an LNA at larger bound.)*
*2026-10-06* · **`.venv/bin/python workshop/rounds/037/theorist_d3.py hand`; `... enum 6`; `... bfs file:workshop/rounds/037/theorist_d3_hits_n6.json:0 150`** · *workshop round 037, theorist, refereed by skeptic*

Referee re-ran all three: the (3, 1) example (checked by hand too), counts 167 / 27 / 7 / 16 and the BFS (228 expanded, no LNA) reproduce. Mostly a restatement of E-128's limit (its layered (3, 2) algebra); new are the (3, 1) example and the n = 6 enumeration (cores of three paths of the listed length shapes, 1 or 2 out-arrows, every set of commutations; no pendants). Exclusion from walks uses only the Coxeter key (a necessary condition). Caveats: the submission's prose lists (7, 1) among the BFS rows; the output has (7, 0) and no (7, 1); "the 16 are one class" was judged by counts only and is not claimed here; the BFS is a bounded miss, not a proof of non-equivalence. So E-131's d = 2 stays empirical and is a statement about derived classes, not the gate. Open: close the BFS of every n = 6 LNA derived class and tabulate (d, J) exhaustively; an invariant separating the 16 key coincidences from LNA classes.

---

## E-133 — The 5 out-degree 3/4 parallel rows of E-129 are 3 algebras (dim A 39, 64, 75; two pairs under the vertex swap 1 <-> 3 by T-table and Cartan invariants, plus one); J_i != 0 comes from a relation p1 b = p2 b on the single non-parallel out-arrow, with e_iAe_8 = 0 at exactly those i; three rows past the E-131 cap have J_i != 0 with d_i = 4, 4, 5
*2026-10-06* · **`.venv/bin/python -u workshop/rounds/037/skeptic_dump.py 570 7840 workshop/rounds/037/skeptic_rows.pkl` (about 510 s, load-dependent), then `skeptic_kernel.py`, `skeptic_mult.py`, `skeptic_orbits.py` on the pickle** · *workshop round 037, skeptic, refereed by theorist*

The referee re-ran the walk (8 min 34 s): same 5 rows (n = 8 c0, expansions 6820, 7424, 7822, 7831, 7836), same J_i supports ({3,5}, {1,5}, {3,5}, {1,5}, {1,3,5}); the kernel output is identical. Three algebras is certain as a lower bound (dim A separates the groups); the pairings of 7822/7831 rests on invariants (their `canonicalKey`s differ), not on an isomorphism of presentations. Every null vector of g_i uses only the image under the one non-parallel arrow, so the parallel multiplicity m (2, 2, 2, 2, 3) is not what produces J_i != 0; why #{J_i != 0} = m (2, 2, 3 per algebra) is unexplained (chance not excluded). The rows 7822, 7831, 7836 have dim J_i = 1 with d_i = 4, 4, 5 (consistent with E-128's L1), so E-131's d_i = 2 at J_i != 0 does not extend past its 5 958-expansion cap on c0 for out-degree >= 3 with parallel arrows; E-131 itself claimed only its capped sample, and its d = 2 data at out-degree <= 2 is untouched. The d_i, dim e_iAe_8 and Cartan tables behind this are in no saved output file (the referee could not check them without re-running); the e_iAe_8 dimensions for i with J_i = 0 are not tabulated. Warning: `canonicalKey` can return None; equal None keys are not evidence.

---

## E-132 — The n = 7 key-preserving BFS closure of the both-die classes (idx 1: 12 LNAs, 38 targets; idx 3: 58 LNAs, 6 targets) does not fit in one command: frontier ratio about 2.4 (class 1) and 2.1 falling to 1.9 (class 3); 0 of the 44 targets reached in 240 s per class
*2026-10-05* · **`.venv/bin/python workshop/rounds/035/toolsmith_closure.py plan CLASS SECONDS` (CLASS 1 or 3, SECONDS = 240)** · *workshop round 035, toolsmith, refereed by skeptic*

Same BFS as E-126's `reach` (expand acyclic algebras, mutate at every gate-admitted vertex, drop illegal-relation children, keep children with the class Coxeter key, dedupe by `canonicalKey`). Class 1: 11 938 expansions, 29 318 algebras seen, frontier ratios 2.23, 2.21, 2.24, 2.33, 2.53, 2.50, 2.42 (levels 2..8; a plateau, last 2.42). Class 3: frontier 194, 502, 1 134, 2 434, 5 176, 10 674, 20 566 (ratios falling 2.59 to 1.93); 19 477 expansions, 40 043 seen. 0 of the 44 targets reached, so "not found", not "unreachable" (repeats E-126(3) at no greater depth). The referee re-ran at 120 s per class (0 of 38, 0 of 6, identical level frontiers). Closure times (class 1 more than 8 h, with 10^6 seen near level 13) are extrapolations at constant ratio, not measured; memory not measured; the number of None-key children dropped is not counted. No overnight run is approved. Open: E-126's reverse direction (mutate each target, look for an LNA child) sized next.

---

## E-131 — On capped 500 s walks (n = 8 classes c0, c1, c2; n = 9 c0) no gate-admitted row with J_i != 0 has d_i = dim e_iAe_v >= 3: all 285 such rows have d_i = 2, dim J_i = 1; 28 rows with d_i >= 3 (27 at d = 3, 1 at d = 4) all have J_i = 0
*2026-10-05* · **`.venv/bin/python workshop/rounds/035/experimentalist_dhist.py` (see `workshop/rounds/035/experimentalist.md` for arguments; outputs `experimentalist_dhist_n8c{0,1,2}.txt`, `_n9c0.txt`)** · *workshop round 035, experimentalist, refereed by theorist*

Rows are (algebra, v gate-admitted, i with a path to v). (d, j) counts: n = 8 c0 (2 algebras) (2,1) 109, (3,0) 18; c1 (8 algebras) (2,1) 49, (3,0) 9, (4,0) 1; c2 (18 algebras) no J != 0 in 336 rows with d = 2; n = 9 c0 (2 algebras) (2,1) 127, no d >= 3. No (d, j) with j > d - 1 (consistent with E-128 L1). What is new is the absence of d >= 3 with J != 0; "d_i = 2 exactly at J != 0" largely follows from L1 plus the data and is not claimed separately. Caveats (referee): walks are capped, not closed (5 452 to 10 732 expansions), restricted to one key class and the legality filter; d >= 3 first appears at BFS level 7-8, the edge of the cap, so the sample is thin there (the referee's 150 s re-run did not reach it; the d <= 2 part reproduced); levels 8-9 are partial; distinct-algebra counts per class were not reported and the cap is time-based, so counts are load-dependent. E-118 reports max d up to 8 at depth 8, so the bound is not shown for deeper walks. Bears on E-126 and E-128.

---

## E-130 — Hom(N,N[-1]) = {(y_b): y_b in J_t(b), sum_b b y_b = 0} for any finite-dimensional A and loopless v, so "AI 2.32(b) mutation is silting-not-tilting iff some J_i != 0" holds without acyclicity (given AI 2.31); on a cyclic quiver only the dimension count changes
*2026-10-05* · **`.venv/bin/python workshop/rounds/035/scholar_hom_nn.py` and `.venv/bin/python workshop/rounds/035/scholar_gate_cyc.py`** · *workshop round 035, scholar, refereed by skeptic*

Setting as E-128. (M1) a chain map N -> N[-1] has only the component f^1: P_v -> D' = (+)P_t(b), no homotopies, conditions f^1 g = 0 and g f^1 = 0, giving the formula above. (M2) Hom(T,T[-1]) = (+)J_i + Hom(N,N[-1]); if all J_i = 0 then every y_b = 0 (v loopless), so Hom(T,T[-1]) != 0 iff some J_i != 0. This removes E-128's L2 hypothesis ("no path back to v") from the iff. (M3) On a cyclic quiver Hom(T,T[-1]) = sum dim J_i + dim Hom(N,N[-1]) with the second term possibly positive; "= sum J_i" is acyclic-only. Computed (own Hom-complex code, mod 32003; referee re-ran, all rows match): E-080 square (1, 0, 1); v -> t -> v with rad^2 = 0 (1, 1, 2; v not gate-admitted); v -> t -> x -> v rad^2 = 0 (1, 0, 1); a 4-vertex cyclic gate-admitted case (2, 2, 4); Hom(T,T[1]) = 0 in all six. Not claimed: silting (AI 2.31, cited). Caveat: the repo gate enumerates simple paths only, so E-128's L1 (dim J_i <= d_i - 1) is not guaranteed on cyclic quivers (uninvestigated). Walks and LNAs are acyclic, so this does not change any walk result. *[Round 055, E-171: AI 2.31 now read from the source; the Hom(N,N[-1]) term vanishes when all J_i = 0 by the proof of 2.32.]*

---

## E-129 — Out-degree 3 and 4 rows with J != 0 on the n = 8 c0 walk are real Cartan failures (5 of 5 rows; the Cartan discrepancy sits at the J_i support); E-113's "0 rejects at out-degree >= 3" holds only for its prefix
*2026-10-05* · **`timeout 10m .venv/bin/python -u workshop/rounds/034/skeptic_outdeg3.py 8 0 560 9000` (560 s; output `skeptic_outdeg3_n8c0.txt`)** · *workshop round 034, skeptic, refereed by scholar*

On the guarded n = 8 c0 walk (about 8 500 expansions, load-dependent; rows deterministic) the gate-admitted rows with out-degree >= 3 and J != 0 are 5 (expansions 6 820, 7 424, 7 822, 7 831, 7 836; 4 at out-degree 3, 1 at out-degree 4; all with parallel out-arrows into vertex 8). All 5 fail `mutateAtVertex(..., checkCartan=True)`: the gate is blind to J != 0 at out-degree 3, 4 as at out-degree 2 (E-116). A control of the first 200 out-degree >= 3 rows with J = 0 (41 parallel, 158 simple, 1 out-degree 4) is all congruent. In each of the 5 rows the nonzero entries of R C R^T - Cartan(child) lie exactly at (v, i) with J_i != 0; the number of such i equals the parallel multiplicity in these rows (2, 2, 2, 2, 3; not tested further). The E-124 socle reading was not refuted (the agreement is a consistency check, J being computed by the same reading).

**Limits (referee).** The J = 0 control is the first 200 rows in walk order (E-113 saw 3 494 rows), so "J != 0 iff Cartan fails" is shown only for the sampled rows; positives and controls come from different walk depths. The 5 rows may be 3 orbits (6 820/7 424 and 7 822/7 831 look like mirror pairs, unchecked). Discrepancy values, not only supports, are not reported. The relations are messy (repeated paths, three-term), outside the scalar-1 two-term regime of E-112. Does not reach other classes or n = 9. No library change.

**Reproduction.** the command above (from the repository root).

## E-128 — On a gate-admitted v, dim J_i <= d_i - 1 (d_i = dim e_iAe_v); Hom(N,N[-1]) = 0 on acyclic algebras so Hom(T,T[-1]) = sum J_i; "d_i <= 2 whenever J_i != 0 on walks" is not implied (a layered algebra has d = 3, dim J = 2)
*2026-10-05* · **`.venv/bin/python workshop/rounds/034/theorist_dimji.py hand` (2 s), `... walk 7 0 1500` (31 s), `... walk 8 0 600` (31 s)** · *workshop round 034, theorist, refereed by experimentalist*

(L1) `isMutable` rejects v iff some nonzero path into v has p b in I for all out-arrows b, so J_i contains no nonzero path image; paths span e_iAe_v, hence J_i is a proper subspace: dim J_i <= d_i - 1, J_i != 0 forces d_i >= 2, and d_i = 2 with J_i != 0 forces dim J_i = 1 (E-116's "the gate tests single paths" as a dimension bound). (L2) If no oriented path leads from an out-neighbour of v back to v (Q acyclic), chain maps N -> N[-1] reduce to f^1 in sum_b e_{t(b)} A e_v = 0 and Hom(D,N[-1]) = 0, so Hom(T,T[-1]) = Hom(N,D[-1]) = sum_i J_i; given T silting (AI 2.31, cited) "silting not tilting iff some J_i != 0" for acyclic A. Example: E-080 square (a->b, a->c, b->d, c->d, d->e, abde = acde): d_a = 2, J_a = k(abd - acd), Hom(T,T[-1]) = k. Layered m = 3 (i -> a1,a2,a3 -> v -> t1,t2, with p1 b = p2 b = p3 b for both b): gate-admitted, (d, dim J) = (3, 2), so dim J = 1 is not forced in general. Walk prefixes (gate-admitted v, all i with a path to v): n = 7 c0, 1 500 expansions: (d, J) = (0,0) 2 107, (1,0) 5 054, (2,1) 8; n = 8 c0, 600: (0,0) 828, (1,0) 2 870, (2,0) 57, (2,1) 2; no violation of J <= d - 1, no d >= 3. Missing for E-126's "dim J_i = 1": a bound d_i <= 2 at J_i != 0 on walks (E-118's cone estimate allows d up to 8). *[Round 055, E-171: AI 2.31 verified against the text.]*

**Limits (referee).** "d_i = 2 forces dim J_i = 1" is false as worded (57 rows have (2, 0)); only d_i = 2 and J_i != 0 does. L2 is proved for acyclic quivers only, no cyclic case was run; its silting-not-tilting reading is conditional on T being silting (AI 2.31, not re-derived or compared with the text) and on N being the repo's mutation. The J != 0 walk samples are small (8, 2, 1 rows); the layered d = 3 example lives in the script only. Referee extra: `walk 8 1 400` no J != 0; `walk 9 0 300` (2,1) once, no violation. No library change. *[Round 055, E-171: "cited, not re-derived or compared with the text" is superseded; AI 2.31 is read.]*

**Reproduction.** the commands above (from the repository root).

## E-127 — In the one failing n = 11 class of E-120, the image class at n = 10 is a function of (K, core word) over 77 keys (0 conflicts); 12 core words go to I1 at K = 3 and to I2 at K = 4
*2026-10-05* · **`timeout 10m .venv/bin/python workshop/rounds/034/maverick_endtable.py` (about 80 s)** · *workshop round 034, maverick, refereed by skeptic*

Class key (1,1,0,-1,-2,-3,-3,-2,-1,0,1,1), 1305 LNAs, orbits 15107 (943) and 15035 (362). 82 end deletions have free run K >= 3 (66 with K = 3, 16 with K = 4; head and tail equal). Images: I1 key (1,1,0,-1,-2,-2,-2,-1,0,1,1), I2 key (1,1,0,-1,-2,-3,-2,-1,0,1,1). K = 3 ends: head 15107 -> I1 17, I2 16; 15035 -> I2 5 (tail equal); all K = 4 ends go to I2 (orbit 15107: 8, 15035: 1 per side). The image is a function of (K, core word read from the deleted end, zeros stripped): 77 keys, 0 with two images; the 12 words 3, 23, 203, 223, 2003, 2023, 2203, 2223, 20003, 20203, 22003, 22203 are in both sets (I1 at K = 3, I2 at K = 4). Hypothesis (not tested): the failure is "K = 3 is one short": the image has a free run of 2 (the K = 2 regime of E-120) against 3.

**Limits (referee).** The room-to-move reading is the author's interpretation of the table, not a result. Head-end words reverse the digit string (a guess; `mirrorRow` unused), and head counts equal tail counts as mirror symmetry would give, so the tail table carries the claim. E-120 already records the failing class, the two images, the split in 15107, "K >= 4 holds" and the 66 / 16 end counts; new here are the same-core K = 3 against K = 4 comparison and the function statement. One class, n = 11 only; the K = 2 extension and n = 12 are not run. No library change.

**Reproduction.** the command above (from the repository root).

## E-126 — Both-die squares exist at n = 6 as gate-admitted J != 0 algebras, but none of the 42 enumerated has an LNA Coxeter key; 48 do at n = 7 and 1 408 at n = 8; capped n = 7 walks found none of the 44 candidates; dim J_i = 1 on every walk row
*2026-10-04* · **`.venv/bin/python workshop/rounds/033/experimentalist_bothdie.py` (enumeration, outputs `experimentalist_hand.txt`, `experimentalist_enum_n6n7.txt`, `experimentalist_reach_n7.txt`), `.../experimentalist_dimji.py` (outputs `experimentalist_dimji_n*.txt`)** · *workshop round 033, experimentalist, refereed by theorist*

"Both-die": v with out-arrows b1, b2, paths p1, p2 into v with p1 b1 = p2 b1 and p1 b2, p2 b2 both killed by monomials. Hand-built at n = 6 it is gate-admitted with J = Hom(S_v, e_iA) != 0 (dim J_1 = 1; tiltingPlus False, code W True), so both-die is not impossible below n = 8 as an algebra. In the enumeration (4 core shapes, all monomial kill choices, one-arrow pendants, scalar 1) 0 of 42 gate-admitted J != 0 algebras at n = 6 have a key in the n = 6 LNA key set (necessary test only); at n = 7, 48 do (44 on the core with two length-2 sides, 4 on the (2,3) core), at n = 8, 1 408. Cores with an arrow side never get an LNA key (0 of 21 736 at n = 8); the key-level reason is not derived. Capped BFS of the two n = 7 LNA classes carrying those keys (23 092 and 13 785 expanded) contains none of the 44: "not found", not "unreachable". On walk rows with J != 0 at n = 6, 7, 8 (c0, c1, capped), dim J_i is 1 in every case, always at an i with dim e_iAe_v = 2; 1 to 3 vertices i per row have J_i != 0.

**Limits (referee).** The n = 8 enumeration counts come from an unsaved run (rerun about 6 min); "243 of 243" does not match per-file counts (n = 8 c0 file alone shows 179); `enum` was not rerun by the referee, so "0 of 42" is unchecked. The 136 out-degree 2 J != 0 rows at n = 8 c0 against E-113's 61 differ by walk length (6 855 expansions against a 540 s run); on the same 600-expansion prefix the two scripts agree. The walk contains at least 4 gate-admitted out-degree 3 rows with J != 0, all with parallel out-arrows: new relative to E-113's prefix result, not a contradiction; whether the mutation really fails at them (`checkCartan=True`) was not run. The statements hold "in the enumerated families" only. No library change.

**Reproduction.** the commands above (from the repository root).

## E-125 — In the n = 8 c0 walk every gate-admitted parent already carries the c0 LNA key (3 585 of 3 585 out-degree 2 rows), so the key test has no base rate there; in E-123's layered family 0 of 2 704 members, including 0 of 1 003 circuit-free and 0 of 108 pure-W, have an LNA key, so E-123's key absence is not evidence
*2026-10-04* · **`.venv/bin/python workshop/rounds/033/toolsmith_baserate.py layers 3`, `... layers 4` (17 s), `... walk 8 0 3000` (190 s; output `toolsmith_baserate_walk_n8c0.txt`)** · *workshop round 033, toolsmith, refereed by skeptic*

Walk, 3 000 expanded n = 8 c0 algebras: out-degree 1 / 2 / 3 / 4 rows 8 621 / 3 585 / 559 / 5. The parent column is c0 by construction (the walk keeps key-preserving algebras); of the 3 585 out-degree 2 children 3 543 are in c0 and 42 are not (not matched to E-116's rejects). So 100% is not a base rate for E-123. Layered family (E-123's, m = 3, 4): 18/107/100 and 108/1 003/1 593 members (W / circuit-free / non-W with J != 0), LNA key hits 0 in every category (LNA key sets of size 6 and 11). The zeros are probably structural (the family never contains an LNA-keyed member; conjecture, untested: no variant with sinks attached elsewhere was run), so the test cannot separate non-W circuits from W or circuit-free members in that family: E-123's "weakly informative" sharpens to "uninformative". Do not cite as evidence about non-LNA-derived algebras.

**Limits (referee).** The non-W population here (1 593 at m = 4) differs from E-123's 900/962 and is unreconciled. No m = 2 row, no positive control. Walk is the key-preserving BFS only. No library change.

**Reproduction.** the commands above.

## E-124 — Aihara-Iyama 2.32(b) at a vertex reduces exactly to J_i = Hom(S_v, e_iA) = Hom(N, P_i[-1]) (no monomial hypothesis); verified on E-068 step 7 and E-080; E-123's "H^{-1}(cone)" should read H^{-1} RHom(cone, A)
*2026-10-04* · **`.venv/bin/python workshop/rounds/033/scholar_socle.py` (1.5 s)** · *workshop round 033, scholar, refereed by skeptic*

The minimal right add(D)-approximation of P_v (D = sum of the other P_j, v loopless) is the projective cover of rad P_v built from the out-arrows of v; AI 2.32(b) then says the mutation is tilting iff x |-> (xb)_b is injective on e_iAe_v for every i != v, whose kernel is {x : x rad A = 0} = Hom(S_v, e_iA) = J_i. This closes E-068's "appears to be one map, no derivation" (AI 2.32(b), Ladkani 2.3(c) and `tiltingPlus` agree) and E-123's "AI 2.31/2.32 check not done". Degree: J_i = H^{-1} Hom(N, P_i), not H^{-1}(N). Script: kernel count of the socle map equals that of the `tiltingPlus` map on E-068 step 7 (i = 8, dim 2, J = 1, coker 0) and E-080 n = 5 (i = 1, dim 2, J = 1); the Cartan defect of the rewrite lies only at (row v, that i). Mostly consequences of E-068, E-080, E-097, E-123; no new obstruction to circuits (E-123's conclusion stands).

**Limits (referee).** Two parents, both with coker 0 and dim J = 1: the coker treatment and degree claim are untested with coker != 0 or dim J >= 2. "Silting-not-tilting iff some J_i != 0" is half shown: Hom(N, N[-1]) is not addressed; the "J = 0 implies tilting" direction cites AI 2.32(b) and is not re-derived. The Euler identity is rank-nullity (checks the code). The repo's "left mutation" is AI's mu^- by the author's reading; the printed AI text was not compared (arXiv blocked). No library change. *[Round 055, E-171: "half shown" is closed: 2.31 + 2.32(b) give the iff, Hom(N,N[<0]) = 0 follows from Hom(N,D[<0]) = 0 in the proof of 2.32. The text was compared.]*

**Reproduction.** the command above.

## E-123 — The two-term kernel structure alone does not exclude nn 2-cycles or circuits >= 3: layered hand algebras at n = 6..8 realise every circuit shape with J != 0, and none of the 962 non-W circuit members (plus pendants) has an LNA Coxeter key
*2026-10-03* · **`timeout 10m .venv/bin/python workshop/rounds/031/theorist_t3.py 2` (12 s), `.../theorist_layers.py 3 2`, `.../theorist_layers.py 4 1` (84 s)** · *workshop round 031, theorist, refereed by experimentalist*

Reduction (derived, not tested numerically): for a gate-admitted v the minimal left approximation of P_v is the sum of the P_tb over out-arrows b, so J_i = {x in e_iAe_v : x * rad A = 0} = Hom(S_v, e_iA) (copies of S_v in the socle of e_iA) = H^{-1} of the mutation cone; a circuit in Gamma_i is therefore "the left mutation is silting but not tilting" (the socle / H^{-1} wording is not elsewhere in `research/`; the Aihara-Iyama 2.31/2.32 check is not done). Consequence: the shape of g_i cannot forbid nn or long circuits; whatever does must be derived equivalence to an LNA. Layered family i -> {a_k} -> v -> {t1,t2} (n = m + 4): non-W members with J != 0 and no single path in J: 1 (m = 2), 48 (m = 3), 900 (m = 4), all with 0 LNA-key hits, with 0..2 pendants; hand circuit-3 example T3 (n = 7) and D (n = 6): 0 hits in 180 and 130 pendant extensions. Control: W plus one pendant reaches an LNA key (6 of 10), W plus two pendants 30 of 130. *[Round 055, E-171: wording slip: "left approximation" should read "right approximation" (right modules, arrow cover P_tb -> P_v); J_i = Hom(N,P_i[-1]) with N = cone(g)[-1]. The AI 2.31/2.32 check is now done (E-171).]*

**Limits.** The key test is necessary only (a miss is an obstruction, a hit proves nothing). No base rate for "key is an LNA key" in the family is given, so 0 hits is weakly informative: the pure-W members at m = 3, 4 (6, 36) also have 0 hits, so the control is empty for m >= 3. The family is thin (one source, one v with two sinks, scalar 1, no relations on the a_k side, pendants not attached at the a_k or i with relations). The 180 vs 130 extension counts and the m = 4 nn / W+nn split were not reproduced by the referee. No proof; no library change.

**Reproduction.** the commands above.

---

## E-122 — The 25 loose-shape W-false rows at n = 6, 7 class 0 are all "half-W": the monomial kills one term of p1 b1 = p2 b1 and not the other, so J = 0; the 23 loose accepts at n = 8 c0 have the same pattern and the 61 rejects are the rows where both terms die
*2026-10-03* · **`timeout 10m .venv/bin/python -u workshop/rounds/031/skeptic_loose.py 6 0 3000` (also `7 0 2522`, `8 0 5145`; 100-170 s); outputs `skeptic_loose_n{6,7,8c0}.txt`** · *workshop round 031, skeptic, refereed by scholar*

Per (relation R, monomial M) pair on the E-116 walks. n = 6: 5 pairs, all Half (exactly one of p1 b2, p2 b2 in I); n = 7: 20, all Half; n = 8 c0: 84 = 23 Half + 61 Both. In every pair the W clause (p1 - p2) b2 in I, the "both die" pattern and J != 0 coincide (109 pairs, no mismatch). The 25 n = 6, 7 rows are arrow-versus-path squares (term lengths (2,1) or (1,2)); the n = 8 Half rows have lengths (2,1)/(1,2) x14, (2,2) x5, (2,3)/(3,2) x4. So answering E-116's open question: W and the gate do not differ between n = 6, 7 and n = 8; what differs is that the capped n = 6, 7 walks contain no both-terms-die row.

**Limits.** Referee: of the 61 Both rows, 7 have M as a suffix of both terms (so "the second term dies by a different relation" is false for those); the "gate" agreement is taken from E-113/E-116, not computed by the script; "100% of the 25 have a single-arrow term" is read from the length key, not printed per row. Whether the absence of Both rows below n = 8 is walk reach or the algebras is undecided (capped prefix walks). No library change.

**Reproduction.** the commands above.

---

## E-121 — Hand-built doubled-arrow parents (W-type, cancels, parallel out-arrows, G) are gate-admitted, have J = 1 and fail the Cartan check; the code's W flags all but a tripled-arrow H chain, and the `dim e_iAe_v` count agrees with an independent exact-rank count on 33 580 pairs: the E-119 parallel-arrow caveat is lifted for random acyclic quivers on 4..6 vertices
*2026-10-03* · **`.venv/bin/python workshop/rounds/031/toolsmith_parallel.py --controls` (1.5 s); `timeout 10m .venv/bin/python workshop/rounds/031/toolsmith_parallel.py --dimcheck 1500 2` (18 s)** · *workshop round 031, toolsmith, refereed by skeptic*

Eleven hand cases (P1..P6 positives with a doubled or tripled arrow, N1..N3 negatives, plain twins D0, W0): every positive is gate-admitted, J = 1 (an independent rank agrees) and `mutateAtVertex(..., checkCartan=True)` fails; negatives are congruent. W (the E-113 code) is True on P1..P4 and on the "cancels" case P3, False on P6 (tripled H chain: W tests only one pair of out-arrows). Because the code's W is "x b2 in the ideal", it is True on the nn case too and cannot separate nn from nz; E-112's "W misses D" refers to the narrower ground-path reading. Dim check: 1 132 random acyclic quivers (4..6 vertices, >= 1 doubled arrow, 1..4 monomial / two-term relations, seed 2), 7 571 (i,v) pairs, 0 dim mismatches, 0 J mismatches at 3 579 vertices (J > 0 at 125); 3 271 mutated children, 26 009 pairs, 0 dim mismatches. So E-119's dim 2 at depth 4 is not a parallel-arrow counting artefact.

**Limits.** The check validates path and ideal-rank counting only (same generator and `relationsFrom` as the code under test; scalars +-1; n <= 6); the n = 8 walk algebras were not re-counted. W was not run against J on the random sample, so "W and J agree on parallel rows" is shown only for the hand-built cases. W's out-degree >= 3 behaviour is untested. No library change.

**Reproduction.** the commands above.

---

## E-120 — Deleting a free end of K >= 3 free vertices still sends a source class to one image class at n = 8, 9, 10 with the E-117 labels (3/3, 6/6, 12/12 classes) but not at n = 11 (20 of 21 classes; one class splits inside a single orbit); K >= 4 holds on the 10 resolved classes at n = 11
*2026-10-03* · **`timeout 10m .venv/bin/python workshop/rounds/030/maverick_endstrip2.py 10` (also `8`, `9`, `11`; 15 s, 61 s at 11) and `workshop/rounds/030/maverick_fail11.py` (~70 s)** · *workshop round 030, maverick, refereed by skeptic*

Rerun of E-114's free-end rule with the corrected class labels of E-117 (no '?' images left). Classes with an end of free length >= K0 whose ends all map to one image class (transported / classes): K0 = 3: n = 8 3/3, n = 9 6/6, n = 10 12/12, n = 11 20/21; K0 = 4: 2/2, 3/3, 6/6, 10/10; K0 = 2 fails in 0 / 1 / 2 / 9 classes at n = 8 / 9 / 10 / 11. The n = 11 failure: key (1,1,0,-1,-2,-3,-3,-2,-1,0,1,1), 1305 LNAs, images of keys (..,-2,-2,-2,..) on 34 ends and (..,-2,-3,-2,..) on 60; orbit 15107 splits 34 + 48, orbit 15035 sends 12 to the second image. The split lies inside one free/edge/double orbit and the two images have different Coxeter keys, so it is neither a source-label nor an image-label artefact. Referee reproduced every number.

**Limits.** "K >= 4 holds at every n" is over resolved source classes only: 418 of the 442 n = 11 LNAs are unresolved by the profile (E-117) and dropped as sources, and how many of them have a K >= 4 end was not counted. That the K = 3 ends (66 of 82 failing-class ends; K = 4: 16) carry the failure is read from the K0 runs, not tabulated per end. No derivation; no library change.

**Reproduction.** the commands above.

---

## E-119 — In the n = 8 class 0 and class 1 capped walks max dim e_iAe_v is 1 at BFS depth <= 3, first reaches 2 at depth 4, and keeps growing (class 0: 4 at depth 6, 6 at depth 7, 8 at depth 8): the dimension is not bounded by 1 or 2
*2026-10-03* · **`timeout 10m .venv/bin/python workshop/rounds/030/experimentalist_dimdepth.py 8 480 0` (and `... 8 480 1`); outputs `experimentalist_dimdepth_n8c0.txt`, `_n8c1.txt`** · *workshop round 030, experimentalist, refereed by theorist*

Walk capped at 480 s per class; whole levels only below the last: class 0 depths <= 8, class 1 depths <= 6. Max over all ordered pairs of dim e_iAe_v (= number of paths minus ideal basis): all 1 at depths 0-3 (146 and 356 algebras); dimension 2 first at depth 4 (6 of 80 at c0, 12 of 508 at c1); at c0 max 4 occurs at depth 6 (2 algebras), max 3 first as a maximum at depth 7 (20), 8 at depth 8; at c1 max 3 at depth 6 (14). On E-115's out-degree 2 rows the max is 1 up to depth 4, 2 from depth 5. The referee reproduced the whole levels (c0 depths 0-7, c1 depths 0-5) at 150 s caps.

**Limits.** "Depth" is BFS depth through **acyclic-quiver algebras only** (cyclic ones are neither measured nor expanded), so "first at depth 4" is for that restricted graph. dim is computed from vertex-sequence paths and is unvalidated for parallel arrows: the first dim-2 example at c0 has a doubled relation `[5,4,6],[5,4,6]`, so dimension 2 (and maybe the large values) can come from parallel arrows, not circuits. No Hom between modules was computed, so nothing is established about a thin-module bound. The depth-7 and 8 rows of the c0 table are partial-level adjacent; the script's "last depth" print is off by one.

**Reproduction.** the commands above (counts of the last, partial level vary with load).

---

## E-118 — Cone estimate for the mutation step: dim e_iAe_v of the child is at most max(d, M d) off the diagonal, M = out-degree at the mutated vertex v (parallel arrows counted); 0 violations on 46 586 mutation edges at n = 8 classes 0 and 1, attained on about 1 800; d never grows at an out-degree-1 vertex
*2026-10-03* · **`timeout 10m .venv/bin/python workshop/rounds/030/experimentalist_refscholar_stepwise.py` (400 s walks, capped; see the file for arguments); derivation in `workshop/rounds/030/scholar.md`** · *workshop round 030, scholar, refereed by experimentalist*

Derivation: apply Hom(T_j, -) and Hom(-, T_j) to the mutation triangle T_v -> B -> C, with B the minimal left add(A/P_v)-approximation (Aihara-Iyama, `research/literature/1009.3370-silting-mutation.md`) and Hom(T, T[1]) = 0; this gives dim Hom(T_j,C) <= M max_k dim Hom(T_j,T_k) and the dual. Hence from an LNA one mutation gives thin Hom (d <= 1), and at depth t d is at most the product of M(v_s) over the steps taken (not 2^t; observed M reaches 5 and 6). Referee test: 0 violations on 18 589 (c0) and 27 997 (c1) edges; M = out-degree, whereas the in-degree reading is violated on 1 268 and 1 173 edges. Consequence for E-115: a circuit of k edges needs dim >= k, so k >= 3 needs d >= 3, i.e. at least two mutations with M >= 2 or one with M >= 3. It does **not** bound the circuit components of E-115 (E-119: d reaches 4 and more). The thin-Hom statement for iterated tilted A_n is Assem-Happel as restated in `research/literature/2608.08222-iterated-tilted-type-a.md`. *[Round 055, E-171: same left/right wording slip.]*

**Limits.** The bound is on off-diagonal pairs; the diagonal is not bounded. The depth-form bound was not tested separately (only the per-edge form). The cone estimate is standard; its novelty here is the check against the code's dim count, which has the parallel-arrow caveat of E-119.

**Reproduction.** the command above.

---

## E-117 — The F-047 Smith profile places all 16 unresolved n = 9 and all 176 unresolved n = 10 LNAs in one of the two quipu classes of their key (16/16 into P^(1,4)_(1,0,1); 104 / 32 / 24 / 16 at n = 10), in 3 s and 11 s; it does not carry to n = 11 (24 of 442 placed)
*2026-10-02* · **`timeout 10m .venv/bin/python workshop/rounds/029/toolsmith_snfresolve.py 9` (also `10`; referee ran `11`, 44 s)** · *workshop round 029, toolsmith, refereed by experimentalist*

The unresolved LNAs of E-114 (Coxeter key shared by two quipu classes, orbit search not conclusive) are classified by the profile of F-047 (SNF over Z of g(Phi) per irreducible factor of the Coxeter polynomial, here with SNF of C + C^T added; whether the addition changes any placement was not tested). n = 9: all 16 have the profile of P^(1,4)_(1,0,1), not of P^(1,2)_(1,1,2); n = 10: the 176 split 104 P^(2,3)_(1,1,1), 32 P^(1,5)_(1,0,1), 24 P^(3,3)_(1,0,1), 16 P^(1,4)_(1,0,2). Each resolved class shows one profile. Referee reproduced all counts exactly.

**Limits.** Placement is by exclusion of the other quipu class in the key, so it is necessary evidence for membership. The n = 9 result is F-047's own orbit table (the two orbits of 8); only the n = 10 per-class counts are new, and as a table. At n = 11 the profile places 24 of 442 unresolved LNAs and matches both classes of the key in 418 (3 of 4 keys), so the method does not carry on and the E-114 label gap at n = 11 stays. The soundness basis is F-047's all-LNA check, not the per-class resolved-member counts, which the submission did not give.

**Reproduction.** the commands above.

---

## E-116 — The 61 out-degree 2 rejects of n = 8 class 0 are admitted because the single-path gate cannot see a two-term kernel element (near-tautology); in capped walks (53 162 algebras) no other class at n = 6..8 has an out-degree 2 reject, and the loose D' shape (84 rows at n = 8 class 0) is accepted in 23, and at n = 6, 7 class 0 (5 and 20 rows) in all
*2026-10-02* · **`timeout 10m .venv/bin/python workshop/rounds/029/skeptic_dprime.py 6 0 0 3000` (also the n = 7 and n = 8 invocations in the submission; outputs `skeptic_dprime_n*.txt`)** · *workshop round 029, skeptic, refereed by theorist*

n = 8 class 0 reproduces E-113 (61 out-degree 2 rejects, 4 out-degree 1). Loose D' shape (a relation commuting into one out-arrow plus a zero relation into the other, the skeptic's definition, not E-107's): 84 rows at n = 8 class 0, 61 rejecting and 23 accepted; rule W with K separates with 0 mismatches. The shape also occurs at n = 6 class 0 (5 rows) and n = 7 class 0 (20 rows), all accepted: the absence of rejects at n <= 7 is not an absence of the shape. Out-degree 1 (long square) rejects occur at n = 6 c0 (15), n = 7 c0 (26), n = 8 c0 (4).

**Limits.** All counts but the 61 depend on the caps (1 500-5 145 algebras per class); "class 0 only" is a statement about the sample. The referee found two table cells miscounted (n = 7 classes 1..5: 13 995; n = 8 classes 4..10: 12 000; total 53 162 stands) and the per-class totals for classes 4..10 are in the output files only. Mostly known: E-107, E-108, E-109, E-113. Open: why the 25 loose-shape, W-false rows at n = 6, 7 fail W (does the monomial relation miss p1, p2, or p1 = p2?).

**Reproduction.** the commands above (n = 6 takes 29 s; n = 8 class 0 170-460 s).

---

## E-115 — At n = 8 classes 0 and 1 the circuit graph Gamma_i of every out-degree 2 (row, i) has components of at most 2 edges: no nn 2-cycle, no circuit of length >= 3 (scalar-1 pairs); the 22 rows with both J_b nonzero and J = 0 are "half-W" (20) or two loose pendants (6), not length-2 ground paths
*2026-10-02* · **`timeout 10m .venv/bin/python workshop/rounds/029/theorist_circuit.py 8 150 0` (also `8 150 1`; `theorist_keys.py`; run from the repository root)** · *workshop round 029, theorist, refereed by skeptic*

Capped walks (150 s; c0 8 030 algebras, 3 716 out-degree 2 rows; c1 13 621 algebras, 6 283 rows). Of 28 (row, i) pairs with J_b1, J_b2 != 0 and J = 0 at c0 (row-level cousin of the skeptic's 22; the two sets were not matched), 26 are analysable: 20 half-W (two paths with p1 b1 = p2 b1 != 0, b2 kills only p2) and 6 two loose pendants (b2 kills p1, b1 kills p2, no shared product). Every J != 0 pair is the length-2 ground path of E-112 (46 at c0, 10 at c1). Component sizes: no component with >= 3 edges (ground counted as one vertex, which can only enlarge components). A circuit with k edges needs dim e_iAe_v >= k (proved, easy); observed dim e_iAe_v at admitted out-degree 2 vertices: c0 {0: 1020, 1: 5492, 2: 261, 3: 3}, c1 {0: 1448, 1: 7480, 2: 62}. The Coxeter keys of the hand-built D, W-type/G (one shared key), H are in no LNA or dual LNA key set of the same length, so these three keys cannot occur on a walk; this is no obstruction for other nn or long-circuit algebras.

**Limits.** The theorem (no long circuits on LNA-derived algebras) is not proved. Scalar 1 only: 4 coefficient-2 pairs at c0 are outside the lemma and are the only place a counterexample could sit in these data. n = 8 c0 and c1 only, out-degree 2, no parallel arrows, no n = 9. c1 re-run by the referee (counts moved with load, shapes and headline numbers identical); c0 was checked from the committed output only. Counts depend on the wall-clock cap. Missing: a printed labelled example of each shape.

**Reproduction.** the commands above (about 3 min each; the script needs the repository root as working directory).


---

## E-114 — Deleting a vertex of an LNA at n = 9 keeps same-class pairs together about twice as often as chance (0.43 vs 0.19 at i = j = middle), for no choice of position; stripping a free end of >= 3 vertices gives an image class that depends only on the source class at n = 8, 9, 10 (3, 5, 10 resolved classes)
*2026-10-02* · **`.venv/bin/python workshop/rounds/027/maverick_classes.py 9`; `.venv/bin/python workshop/rounds/027/maverick_null.py 9`; `.venv/bin/python workshop/rounds/027/maverick_endstrip.py 10`** · *workshop round 027, maverick, refereed by toolsmith*

Answers STEERING S-1 questions 1 and 2 on a first sitting. Classes are the Coxeter key, with cospectral keys split by the orbit of free, edge, double moves and the mirror; 16 LNAs at n = 9 and 176 at n = 10 stay unresolved and are dropped. Over 295 298 ordered same-class pairs at n = 9, `delta_i(L)`, `delta_j(L')` share a class with rate 0.37-0.49 for every (i, j) (0.429 at i = j = middle, 0.489 at 1, 1) against 0.17-0.19 over all pairs (n = 10: 0.375-0.467 vs 0.14); the rate is 1.0 for two rigid classes and 0.36 for the 300-member class. A per-LNA "least covered vertex nearest the middle" lands 78% in the modal image class (fixed vertex 69%), and some deletion agrees for 99.8% of every class, which is vacuous. The rule that works: delete a vertex of a free end (left of every relation, or right of every relation) of K free vertices. K >= 3: image class a function of the source class in 3 of 3, 5 of 5, 10 of 10 resolved classes at n = 8, 9, 10; K >= 2 fails for 1 class at n = 9 and 2 at n = 10; K >= 1 fails for 8 of 15 at n = 9. Referee re-ran the class counts, the K0 table and the null: all identical.

**Limits.** All resolved classes having a free end of length >= 3, not all classes; 4 of 262 K >= 3 ends at n = 10 have an image label coarser than a class ('?'), which can only hide a split, and they are not excluded from the 10 of 10. The labelling is validated only by the unresolved counts, no independent route (F-045, mutation search). Small sample (3, 5, 10 classes); n >= 11 not run; no derivation (possibly a consequence of the free move F-028/H-020: not checked). Gap deletions (42 of 42, 184 of 184 one image class) not tested against chance. Question 2 (predictable invariant change) and the motivating scenario (question 3) untouched. The referee found nothing in `research/` stating the K >= 3 rule; F-028 (removing an end relation is one mutation) is the nearest.

**Reproduction.** the commands above (under a minute each; n = 10 about 30 s); other scripts `maverick_*.py` in `workshop/rounds/027/`.

---

## E-113 — Rule W (E-109) has 0 mismatches on 32 132 fresh out-degree 2 rows (n = 8 classes 0, 2, 3; n = 9 class 0 prefix; 1 135 rows with parallel out-arrows), but only the 61 rows of n = 8 class 0 are positives: the converse is tested on one family
*2026-10-02* · **`timeout 10m .venv/bin/python workshop/rounds/027/experimentalist_w.py 8 2 540` (also `8 3 540`, `9 0 540`, `8 0 540`; fifth argument = max expansions for an exact rerun)** · *workshop round 027, experimentalist, refereed by skeptic*

Four capped guarded walks of 540 s (run in parallel, so counts are load-dependent lower bounds): out-degree 2 rows 6 211, 9 989, 10 818, 5 114; W equals (J != 0) on every row. W-and-J != 0 occurs only in n = 8 class 0 (61 rows); classes 2, 3 and n = 9 class 0 have no out-degree 2 reject (agreement of negatives, no positive control). Out-degree >= 3: 3 494 rows, 0 rejects. No row with parallel out-arrows at v is a reject. Out-degree 1 J != 0 rows (4, 0, 6, 110) are the long-square family of E-105. Referee: a deterministic 600-expansion n = 8 class 0 rerun gave 0 mismatches (575 / 2 / 21 split).

**Limits.** The 540 s counts cannot be reproduced exactly (load); a parallel-arrow positive control and the "cancels" branch were not built, so "parallel rows included" exercises a code path, not a positive; the figures "300 parallel at out-degree >= 3" and "1 435 parallel rows" are not in the table and are not checkable. Not claimed: that W is a theorem (see E-112: it is false on hand-built algebras). n = 9 class 0 beyond the prefix: not run, no overnight adopted.

**Reproduction.** the commands above (9 min each); the 600-expansion check takes 23 s.

---

## E-112 — "Reject => W" is not derivable from step 7 and is false for hand-built algebras (cases D, G, H); for relations that are monomials and differences p - q, J != 0 iff the graph Gamma_i has a circuit, and W is its length-2 ground-path case; on walks J != 0 is always a length-2 ground path
*2026-10-02* · **`timeout 10m .venv/bin/python workshop/rounds/027/scholar_pairtest.py --hand`; `... scholar_pairtest.py 8 200 0` (also `8 200 1`, `7 150 0`)** · *workshop round 027, scholar, refereed by theorist*

`J_i = ker(g_i)` is defined by the parent algebra alone; step 7 only supplies the Cartan link (E-099), so no step of `mutateAtVertex` proves or refutes "reject => W". Lemma (proved for relations that are monomials and differences p - q, scalar 1): for gate-admitted v, J_i != 0 iff Gamma_i has a circuit, where Gamma_i has a vertex per nonzero class of e_iAe_{tb} for each out-arrow b and an edge per class of e_iAe_v joining its two products (a zero product is an edge to a ground vertex); a minimal element of J is an alternating sum along a circuit. Out-degree 1: J != 0 gives p1 b = p2 b with p1 != p2 (proved). W = the length-2 ground path; the other length-2 circuit (two classes with equal nonzero products on both arrows, "nn") is the "cancels" branch. Hand-built, gate-admitted, failing Cartan through `mutateAtVertex(..., checkCartan=True)` (referee reproduced, 4 s): D (nn; E-105's 19 two-out rejects), G (out-degree 1, `hasLongSquare` False, J != 0), H (3-term kernel element, no two-term witness). On three capped walks (n = 7 c0, n = 8 c0, c1) J != 0 coincides with "two scalar-normalised path combinations have equal signature" in every row; all 155 J != 0 rows are length-2 ground paths (nz/zn at out-degree 2, n at out-degree 1), never nn, never longer.

**Limits.** The lemma is stated for scalar 1; with scalars lam != 1 a circuit gives a kernel element only if its gains multiply to 1 (referee), so the "iff", the +-1 coefficients and the dimension formula E - V + (components without ground) need "balanced". Relations of three or more terms, out-degree >= 3 and parallel arrows are not covered. D is E-105's example, not new; D, G, H are hand-built and not shown reachable by key-preserving walks (D is not LNA-reachable). Rows are (algebra, v), not distinct parents; counts differ run to run. Why nn and longer circuits do not occur on LNA-derived algebras is open. A tester of W must use `relationsFrom` signs and scalar-normalise (a first version found 55 false mismatches from sum-type relations). Referee did not re-run the walks (saved outputs read).

**Reproduction.** the commands above (`--hand` 4 s; walks about 4 min).

---

## E-111 — `longSquare` fixed for parallel arrows (reads `relationsFrom`, distinct second-to-last arrows); at n = 8 class 1 the old test missed 4 of 16 out-degree 1 J != 0 steps; resumable reject walk `toolsmith_rejwalk.py` with `--ckpt` and `--budget-hours` (resume verified at n = 7; n = 9 class 0 sized, not run)
*2026-10-02* · **`.venv/bin/python -m pytest -q tests/test_longsquare.py -m "not slow"`; `timeout 10m .venv/bin/python workshop/rounds/026/toolsmith_rejwalk.py 8 --class 1 --budget-sec 420 --show 0`; `... 9 --plan`** · *workshop round 026, toolsmith, refereed by experimentalist*

`longSquare` lived only in workshop scripts (rounds 022/023), never in `quivermutation/`; it compared predecessor vertices of the vertex-list `alg.rels`, so two paths through a doubled arrow looked identical. The fixed test reads the arrow relations (`procedure.relationsFrom`) and asks for distinct second-to-last arrows (`workshop/rounds/026/toolsmith_longsquare.py`, `tests/test_longsquare.py`, 3 pass; the parallel-arrow case fails under the old test). On an n = 8 class 1 walk (420 s, 10 106 expansions) all 16 distinct out-degree 1 steps with J != 0 have a long square under the new test; the old test missed 4 (parallel-arrow). The referee's own 420 s run reproduced 4 new-True/old-False and 12 both-True (the out-degree >= 2 count differs, 29 vs 38: load and cap). `toolsmith_rejwalk.py` is the round 023/025 walk plus classifier with `--ckpt`, `--budget-hours` (exit 2 when spent), `--max-exp`; three slices of 1000/2000/3000 expansions at n = 7 class 0 give the same table as one uninterrupted 3000-expansion run (referee re-ran: identical), and `--budget-sec 5` exits 2. Sizing at n = 9 class 0 (2 start algebras): about 14 expansions/s, about 1 KB per algebra, new algebras per level 8, 22, 56, 132, 328, 851 (ratio near 2.5), so a 7-hour slice is about 350 000 expansions and 0.5 GB and the walk may never close.

**Limits.** The old-versus-new comparison over n = 6, 7 (and the referee's two-step sweeps, 4 452 and 22 344 tests) has zero positives and proves nothing; the only real positives are the 4 steps of the n = 8 class 1 walk. Those 4 are relations in the presentation, not shown to be irredundant (E-105's caveat). A 3-term relation whose terms share a penultimate arrow returns False: a definition choice. Not claimed: "reject iff long square" (E-107 stands). SIGTERM checkpointing is untested by the referee. The overnight command is proposed, not adopted (see the round 026 proceedings).

**Reproduction.** the commands above from the repository root; the resume check is in `workshop/rounds/026/toolsmith.md`.

---

## E-110 — In all 42 n = 8 class-0 out-degree 2 rejections the kernel element is a two-term sum x = p + q that one out-arrow kills term by term and the other only as a sum; the reject survives the shorter presentation (15 of the 42 have a reducible relation)
*2026-10-02* · **`timeout 10m .venv/bin/python workshop/rounds/026/skeptic_x.py 8 200 0` (output `workshop/rounds/026/skeptic_x_out.txt`)** · *workshop round 026, skeptic (revision of round 025), refereed by theorist*

Single 200 s run (7 848 algebras, 3 623 out-degree 2 gate-admitted rows): 42 rejects, 46 kernel elements (4 rows have two source vertices); each x has two terms, one out-arrow annihilates each term, the other annihilates only the sum. Control with the shape "each out-arrow is last arrow of some relation path": J = 0 without shape 2 814, J = 0 with shape 767, J != 0 with shape 42, J != 0 without shape 0: necessary in sample, far from sufficient. For 15 of 42 a relation reduces by another (`4513 = 4573` beside `451 = 0`); the reject and the shape persist on the shorter presentation. This agrees with E-107's D' description and with E-109's conjecture; "irredundant" is claimed for `alg.rels` only.

**Limits.** One run: the counts shift between runs (E-108), 42 did not. The x-form was not tested on the 767 accepting rows, so it is a description of the rejects, not a criterion; "a kernel element", not "the" kernel (kerdim is not stated per row). Reducing "46 of 42" in the output is 46 elements over 42 rows. Not shown: why n = 8 and not n <= 7. Marginally new beyond E-107/E-108 (they give the cases; this gives x and the presentation test).

**Reproduction.** the command above (about 3.5 min).

---

## E-109 — Conjecture W: on out-degree 2 mutable rows of three walks (17 802 rows) a step rejects iff some two-term relation p1·b1 = p2·b1 has both sides through v, x = p1 - p2 != 0, and p1·b2 = 0 = p2·b2 in A (0 mismatches; empirical)
*2026-10-02* · **`timeout 10m .venv/bin/python workshop/rounds/026/theorist_collect.py 8 300 1 /tmp/c1.json`, then `.venv/bin/python workshop/rounds/026/theorist_witness.py /tmp/c1.json` (also `8 300 0`, `7 200 0`; `theorist_analyze.py`, `theorist_look.py`)** · *workshop round 026, theorist, refereed by skeptic*

Rows with no parallel arrows. W and kerdim > 0: 55 (n = 8 class 0, of 5 864 rows, 4 924 algebras), 15 (class 1, 6 746 rows, 5 607 algebras), 0 (n = 7 class 0, 5 192 rows); W only 0, kerdim > 0 only 0 everywhere. In every one of the 70 rejects R has two terms and each term of x times b2 is zero separately (none cancels). W => reject follows from E-099 (x lies in the kernel). What separates the 42 from the same-shape accepts in the E-108 control: in a reject, one arrow carries a commutativity relation with BOTH sides through v and the other arrow kills both sides; in accepting same-shape rows either only one side goes through v or the other arrow does not kill both sides. The shape "one arrow carries {M, S2}, the other {S2}" holds for all 55 class-0 rejects and for 114 accepting rows, so shape alone does not separate; W does. The referee re-ran n = 8 class 1 (15 rejects, 0 mismatches, same witness shape).

**Limits.** The converse (reject => W) is evidence only: 70 rejects of one shape, not independent, and the "cancels" branch of W (x·b2 = 0 only as a sum) is never exercised, so W as stated is untested there. Class 0 and n = 7 not re-run by the referee. Counts are rows on a wall-clock prefix (E-108's loads). Parallel-arrow rows (1 413 across walks, all accepts) are skipped, not covered; no n = 9, no classes 2-3, no out-degree >= 3. Not a proof; the step "J is generated by relation-derived elements" is the unproved link.

**Reproduction.** the commands above (walks about 5 min each, witness check under 2 min).

---

## E-108 — Capped walks at n = 8 classes 0, 1, 3 and n = 9 class 0: out-degree >= 2 rejects with no `longSquare` recur at n = 8 class 1 (15 in a 500 s loaded run, 38 solo); n = 8 class 3 and n = 9 class 0 show none in short prefixes, which supports no claim
*2026-10-02* · **`timeout 10m .venv/bin/python workshop/rounds/023/scholar_longsquare.py 8 --class 1 --budget-sec 500` (also `8 --class 0`, `8 --class 3`, `9 --class 0`; outputs `workshop/rounds/025/experimentalist_n8_c0.txt`, `_n8_c1.txt`, `_n8_c3.txt`, `_n9_c0.txt`); `skeptic_odd.py 8 1 500`; `skeptic_n8.py 8 200 0`** · *workshop round 025, experimentalist and skeptic, refereed by skeptic and theorist*

Four runs in parallel on 4 cores (500 s each; algebras visited 10 478, 16 976, 18 269, 8 231). J != 0 rows with out-degree >= 2 and no long square: 48 (n = 8 c0), 15 (c1), 0 (c3, 6 J != 0 rows in all), 0 (n = 9 c0, 85 J != 0 rows, all out-degree 1 with a long square). A solo 500 s rerun of c1 gives 6 / 12 / 38 (out 1 no square / out 1 square / out >= 2), so counts depend on load. The two out-degree 1 rejects with no long square at c1 all have parallel arrows and a repeated-vertex relation such as `[[3,2,5,4],[3,2,5,4]]`: the long square is there and `longSquare` misses it through its presentation test, so they are not a second failure mode (skeptic's inspection, `skeptic_odd_n8_c1.txt`). "Out-degree 2" in the script means >= 2. The 42 n = 8 class-0 rejects reproduce (42 in two 200 s runs): all are BFS-visited parents with the class key (true by construction of the walk), irredundant `alg.rels`, and a control shows that "both out-arrows carry a relation ending through v" is necessary in sample but not sufficient (754 same-shape steps accept, 42 reject).

**Limits.** All counts are lower bounds on a wall-clock prefix of the BFS; the zeros at n = 8 c3 and n = 9 c0 are not evidence of absence. "Same mechanism as E-105" is a shape match only: no kernel element extracted for the 42, and whether a reject survives the shorter presentation (e.g. `4513 = 4573` beside `451 = 0`) is untested. The experimentalist's "second way to break the iff" is withdrawn. Prior record: E-105 already states the n = 8 class-0 count and the two-out-arrow kind; new here is the recurrence at class 1 and the n = 9 prefix. Both submissions were given major or minor revision, not accepted; only the runs are recorded.

**Reproduction.** the commands above from the repository root (about 5-8 min each, cap-dependent).

---

## E-107 — At n = 8 class 0 the guarded-walk statement "reject iff long square" fails: 61 distinct out-degree 2 rejects, each commuting into one outgoing arrow and killed into the other by a zero relation, all failing the Cartan congruence through the real rewrite
*2026-10-02* · **`timeout 10m .venv/bin/python workshop/rounds/025/scholar_n8rejects.py 8 --class 0 --budget-sec 300` (about 5 min; output `scholar_n8rejects_n8.txt`); walk table `scholar_longsquare.py 8 --class 0 --budget-sec 300`** · *workshop round 025, scholar (revision of round 023), refereed by experimentalist*

On guided class-0 walks with 300 s caps, "J != 0 <=> out-degree 1 and a long square on `alg.rels`" holds step by step at n = 5, 6, 7 (E-102) and fails at n = 8: 59 steps with J != 0, 55 of them out-degree 2 without a square. The scholar's script finds 61 distinct (parent, v) rejects, all out-degree 2 (57 with dim J = 1, 4 with dim J = 2), none containing a single path, and all 61 fail the Cartan congruence (`quiverMutationAtVertex` + `reducePathAlgebra`, compared as in round 018) and `tiltingPlus`. The referee reproduced the 61 (same pairs in four runs; algebra count varies with the cap) and checked all of them by a per-arrow kernel computation independent of the shape test: in each, one arrow's kernel equals J and the other's strictly contains it, and the arrow with no commutation always carries a monomial relation ending through v.

**Limits.** Class 0 only, 300 s caps, counts are lower bounds. n = 9 class 0 (500 s prefix, 8 231 algebras, E-108) reached no out-degree 2 reject, so presence of this type is coverage-dependent: do not extrapolate in either direction. The classification is a description of the 61 cases, not an explanation of why n <= 7 walks never reach them; the explicit kernel element was hand-checked for the first reject only. E-102's range n = 5..7 is unchanged; read its "long-sided square" as a shape of reached rejects at n <= 7 only, never for n >= 8.

**Reproduction.** the commands above from the repository root.

---

## E-106 — Mirror-chain depth rule for LNAs with several relations of >= 3 arrows: E-103's two-arrow peeling formula fails on 1/6/24 LNAs at n = 8/9/10, a fitted chain rule has 0 mismatches at n = 8..10 and 13 of 13 out-of-sample depth-3/4 predictions (n = 10..12)
*2026-10-02* · **`.venv/bin/python workshop/rounds/023/maverick_chain.py` (9 s); `maverick_twobig.py 8` (also 9); `maverick_predict2.py` (about 35 s)** · *workshop round 023, maverick, refereed by skeptic*

At n = 8 and 9 rule D1 of E-103 holds on every LNA with two or more relations of at least 3 arrows (236 and 981 LNAs). E-103's peeling formula `1 + min(a, b)` fails only where a big relation is the blocker: 1 LNA at n = 8 (`230302`), 6 at n = 9, 24 at n = 10, all of true depth 2. Replacing it by a "mirror chain" (blocking links through relations of any length) gives 0 mismatches over all LNAs at n = 8..10. Out of sample: `22303022` at n = 10 and seven LNAs at n = 11 (8 of 8). The referee added n = 12 (58 786 LNAs; chain depth distribution among the two-big ones 1: 53 290, 2: 329, 3: 30, 4: 1): `2223030222` is predicted depth 4 and found at L = 4, not L = 3; `2230302200`, `2230303022`, `2230400220`, `2230500022` predicted and found at depth 3 (5 of 5, both directions; `cordcrit` at n = 12, L = 2/3/4, about 3 min each).

**Limits.** The rule is a fit, not a proof. At n = 8, 9 all failures have depth 2, so those data cannot separate the chain from "blocked implies depth >= 2"; only the depth-3 and 4 predictions test it, 13 in number and all in the family "a 2 followed by 3-relations in contact". The n = 10 row is not independent of the fit. "Cord" is E-103's cycle member.

## E-105 — Off the guarded walks, a genuine long relation always makes the step reject (362 apparent long-square tilting steps were redundant presentations), but E-102's `hasLongSquare` is only a one-out-arrow test: 26 hand-built gate-admitted rejections have no such square
*2026-10-02* · **`timeout 10m .venv/bin/python workshop/rounds/023/skeptic_offwalk.py 6 6000 3 A` (19 s; also `5 3000 2 A`, `7 4000 4 A`, `6 6000 5 C`, `7 4000 6 C`); `skeptic_reach.py 6 400` (about 7 min)** · *workshop round 023, skeptic, refereed by theorist*

On about 23 000 random hand-built parents (n = 5, 6, 7; some runs seed a long square, some do not): (1) no gate-admitted tilting step has a genuine long relation (truncation nonzero mod the ideal); the 362 gate-admitted tilting steps that show the square's shape all have a redundant long relation killed by another (e.g. `abd = acd`). So `hasLongSquare` needs a minimal presentation when used off the walks. (2) 26 gate-admitted rejections have no square as `hasLongSquare` tests it: 19 are a vertex with two out-arrows each carrying a long relation (`abde = acde`, `abdf = acdf`), 7 have one out-arrow (a shared longer suffix such as `abdef = acdef`, or a long relation made short by reduction). Counts reproduce (referee: n = 6 run identical). Two examples, one of each of the first two kinds, have Coxeter polynomials in no LNA or relation-dual class at n = 6, so the key-preserving walk cannot reach them.

**Limits.** The 19 two-out examples are false for `hasLongSquare` by construction (it returns False when the vertex has two out-arrows), so this shows E-102's test is narrow, not that "reject iff long square" fails for the right test. The referee did not re-run the reachability script; reachability of the n = 7 examples and of the reduced-relation kind was not tested. Random sampling with no parallel arrows, no length-2 sum relations, `j - i <= 3`. E-102's walk counts are unaffected. Round 023's scholar submission (not promoted, under revision) finds on walks at n = 8 class 0 that 42 gate-admitted rejections have out-degree 2 and no long square (referee run, 200 s cap), so the n = 5..7 "iff" of E-102 should not be extended to n = 8.

## E-104 — The 10 key-moved E-086 parents (n = 8 class 2) all keep the key and pass a new opt-in Cartan-congruence check under the fixed library; the pre-E-091 reduction fails the check on all 10
*2026-10-02* · **`timeout 10m .venv/bin/python workshop/rounds/022/toolsmith_replay.py` (about 3 s; `--old` for the pre-E-091 reduction, a monkeypatch of the old function body) and `workshop/rounds/022/toolsmith_overhead.py`; parents read from `workshop/rounds/014/scholar_walk_n8_c2.txt` (all 10 match the saved relations); `.venv/bin/python -m pytest -q tests/test_procedure.py tests/test_gate_without_tilting.py tests/test_parallel_arrows.py -m "not slow"`: 36 passed. Library: `procedure.mutateAtVertex(checkCartan=...)`, default from env `QM_CHECK_CARTAN=1`, off by default; 2 tests added.** · *workshop round 022, toolsmith, refereed by scholar*

**Limits.** The check sees only Cartan matrices: it certifies Cartan congruence and key preservation for these 10 steps, not that the rewrite is correct. The old-reduction run is a monkeypatch, as in E-087. Overhead is per step (about 15 ms, +165 to 168 % on a gate + mutate + reduce + key step; scholar re-measured a ratio 12.4 on the check alone); no whole-walk cost was measured. Largely E-087, E-091 and E-096 closed step by step; the library option, the per-parent replay and its cost are new. Does not explain E-096's +7 distinct algebras. Referee reproduced all counts, replay time 3 s (not 12 s).

## E-103 — The cord criterion splits into a depth-1 rule (some relation of >= 3 arrows is not blocked) and a peeling depth 1 + min(a, b); E-101's "within 3 steps" holds for n <= 9 only (n = 10 needs 4)
*2026-10-02* · **`NAMES=22230222 timeout 10m .venv/bin/python workshop/rounds/022/theorist_cordcrit.py 10 4` (LNA 2083, first cycle member at depth 4); rule D1: `theorist_cordcrit.py N 1` then `theorist_blocked.py` (variant `sym`), 0 mismatches over all LNAs at n = 6..10 (42, 132, 429, 1430, 4862); `theorist_peel.py workshop/rounds/022/theorist_blocked_depths.txt`; closure census `theorist_closure.py`.** · *workshop round 022, theorist, refereed by skeptic*

A "cord member" in E-089/E-094/E-101 is a reached algebra with arrows >= n and no parallel arrows (its quiver has a cycle); it is not the GLOSSARY quipu cord. Blocked: a relation ends at x1 and one starts at x_{m-1} of the zero path x0 .. xm.

**Limits.** D1 is a fitted rule: variant `sym` was chosen among four (`end`, `start`, `interior`, `sym`) by fit to n = 6..10; referee's out-of-sample check, n = 11 LNAs 8000-8300 (301), gave 0 mismatches. The peeling depth fits 195 of 195 single-big-relation LNAs with depth >= 2 at n = 8..10 (and the predicted `222302222` at n = 11, depth 4, `2222302222` at n = 12, depth 5); it fails for LNAs with two or more big relations (31 mismatches, no formula). The maximum depth 1 + floor((n-4)/2) is exhaustive only for n <= 10 and for single-big-relation LNAs beyond (n = 11, 12: one LNA each), not established as a maximum over all LNAs. The mechanism (mutating at x0 adds x1 -> x0' and x0' -> x_m; for m = 2 the new composite is absorbed so the quiver stays a tree, for m >= 3 the arrow count rises to n) is a sketch, and why a blocking relation stops the move has no derivation. Negatives: all 128 {0,2} LNAs at n = 9 have no cycle member to depth 4; reached algebras from {0,2} LNAs are trees with monomial 2-arrow relations (825 at n = 5, 1481 at n = 6): a census, not a lemma. The derived class contains cyclic algebras without sum relations that the search never reaches. E-101's title is n = 8, so what is corrected is the depth clause as it is quoted, not E-101's data. Refines E-101.

## E-102 — On guarded walks at n = 5..7 none of 479 761 tilting steps has E-099's long-sided square, while every one of 2 104 rejecting (parent, v) does; strict A5 is not selective (0.5 to 1.3 % of tilting steps)
*2026-10-02* · **`timeout 10m .venv/bin/python workshop/rounds/022/experimentalist_shapectl.py N --class C --budget-sec 480` (N = 5, 6, 7; outputs `experimentalist_shapectl_n{5c1,6c0,6c1,7c0}.txt`; n = 5 class 0 is a 24 s run, output not saved).** · *workshop round 022, experimentalist, refereed by theorist*

**Limits (update, round 025: range n = 5..7 only; at n = 8 class 0 the walk reaches 61 rejects without the square, E-107).** The rejecting side comes only from n = 6 class 0 (1 842) and n = 7 class 0 (262); n = 5 and n = 6 class 1 have no rejection and only add to the tilting-side count. The A5-versus-long-square discrimination on the rejecting side is n = 6 only (70.5 % strict A5 against 100 % long square; at n = 7 both are 100 %). Walks are capped at 480 s, so counts are lower bounds and not deterministic. The statement is about steps the walks reach; the "if and only if" is not claimed beyond them, and E-080's hand-built family (tilting steps with a long relation) was not run. `hasLongSquare` is tested on `alg.rels`; whether that equals `procedure.relationsFrom(alg)` was not stated (referee's point 3), so a presentation artefact is not excluded, though the 100 % on the rejecting side suggests none. Referee re-ran n = 5 class 0 (identical) and n = 6 class 0 at `--maxexp 6000` (0 of 22 140 tilting; 102 of 102 rejecting). Supplies the control E-099 named as missing.

## E-101 — At n = 8, every one of the 365 LNAs with a relation of at least 3 arrows has a cord member within 3 mutation steps and none of the 64 with only 2-arrow relations (or none) has one at depth <= 5; no monomial cord at depth 3 for any of the 429
*2026-10-01* · **`workshop/rounds/021/maverick_predict.py 8 3 LO HI` over the four shards (indices 0-428; `maverick_criteria.py` on `maverick_predict_L3_s*.txt`: 365 predicted and found, 64 predicted not and found not, 0 mismatches); the 64 are exactly the sequences over {0,2} (2^6); L = 5 for those 64: 0 cord members (`maverick_predict_L5_zero_s*.txt`); `MONO=1` at L = 3: 0 of 429. Minimum cord depth over the 365: 1 for 347, 2 for 17, 3 for 1 (LNA 205, `223022`).** · *workshop round 021, maverick, refereed by theorist*

**Limits.** An observed fit at n = 8, L = 3 (positives) and L <= 5 (negatives), not a theorem; LNA 205 reaches its first cord at depth 3, so L = 3 is the edge and no L = 4 check was made. The 64 are cordless only to depth 5: E-089 finds n = 8 sum-cord controls at depth 6, so "cordless" is not established. `MONO` has no positive control at n = 8 (E-094), so 0 of 429 is not a measured rate. The heuristic (a relation of >= 3 arrows becomes a sum relation) is unproved and does not explain why 18 LNAs need more than one step; the proposed proof route for the rad^2 = 0 direction is unchecked. Refines E-089's "a 3 early in the sequence" to relation length. Referee re-ran 20 LNAs (match) and the criterion table on the committed shards; did not re-run the L = 5 negatives. The proposed non-MONO L = 5 overnight walk of the 365 (about 4.5 CPU-hours) is not added to `OVERNIGHT.md`: the criterion already says which 365 carry cords.

**Reproduction.** `for i in 0 1 2 3; do timeout 10m .venv/bin/python workshop/rounds/021/maverick_predict.py 8 3 $((i*108)) $((i*108+107)) > /tmp/p$i.txt; done` (about 3 min per shard); `.venv/bin/python workshop/rounds/021/maverick_criteria.py workshop/rounds/021/maverick_predict_L3_s*.txt`.

---

## E-100 — Over all nondecreasing words with 4-6 letters in 2..9 at n = 12..14, "exactly one placement in the `444` orbit" is not enriched over a pooled-rate binomial null and occurs for words without a 4 as often or more often; the right gap g <= 1 of that placement beats a uniform-position null
*2026-10-01* · **`workshop/rounds/021/skeptic_null.py N` (N = 12, 13, 14, seconds each) and `skeptic_null_gap.py N`. Exactly-one counts for 4-letter words: with a 4 6/9/12, without a 4 6/13/22 at n = 12/13/14 (pools 20/35/56 and 15/35/70); binomial expectation at the stratum rate 7.4/11.8/20.3 and 6.0/14.1/27.1. Exactly-one and g <= 1: n = 14, 11 of 12 (uniform null 4.5) with a 4, 19 of 22 (9.1) without; n = 13, 8 of 9 (3.6); 6-letter words 7/10 (p = .09) with a 4, 7/8 (p = .02) without.** · *workshop round 021, skeptic, refereed by experimentalist*

**Limits.** The words are exhaustive, not sampled; p-values are indicative (words share placements; n = 12..14 are not independent). E-093's 6/9/12 reproduce exactly, so its claim is untouched; what is shown is that it does not separate "has a 4" from "four-letter word" (no-4 counts are larger, partly because the pool is larger). "Not enriched" is relative to the pooled-rate binomial null only. The submission's "same counts" was wrong and is corrected here. `|S|` is 3767 at n = 14; orbit closure (versus the 300000 cap) was not stated by the author or checked by the referee. n >= 15 not run, although a run takes seconds. The g <= 1 concentration describes the orbit's right-end shapes, not 444-flavoured words (the null ignores that placements near the right end are likelier to be in S for any reason). Reads with E-081 (4 versus collapse to `34` inseparable).

**Reproduction.** `for n in 12 13 14; do timeout 10m .venv/bin/python workshop/rounds/021/skeptic_null.py $n; .venv/bin/python workshop/rounds/021/skeptic_null_gap.py $n; done` from the repository root.

---

## E-099 — The rewrite's (k,i) entry is dim coker g_i (from steps 4 and 6) and, given that step 7 returns generators of the whole ideal out of k*, its (i,k) entry is dim ker psi_i; the Cartan congruence then fails exactly when some dim ker g_i != 0; rejecting parents are not all strict-A5
*2026-10-01* · **`workshop/rounds/021/scholar_step7_entries.py`: `--e078` (75 tilting / 6 non-tilting), `5 --class 0` (16 620 steps, 0 non-tilting), `6 --class 0 --budget-sec 500` (99 267 + 1 123 distinct rejecting parents), `7 --class 0 --budget-sec 500` (56 365 + 156); both entries compared on every step, 0 violations. Shapes of the rejecting parents: strict A5 square 767 of 1 123 at n = 6 (156 of 156 at n = 7, strict test only), every one of the 1 123 has a relation of two paths from one vertex ending x, v, e with v having one out-arrow.** · *workshop round 021, scholar, refereed by skeptic*

**Limits.** A derivation sketch for (a) and (b) checked on the ranges above, not a proved theorem. (a) uses e_iBe_{t alpha} = e_iAe_{t alpha}, which the text does not justify (it is tested by the script). (b) is conditional on step-7 completeness, which no script tests separately from the final dimension. Nothing is said about the diagonal or rows/columns i, j != k (E-095 observes no difference), nor about whether B is the true End(T). The shape check is one-sided: no control of how many tilting parents have the long square. The `hasA5` test needs no relation and `hasLongSquare` is loose, so "neither: 0" is weak. Counts at n = 6, 7 depend on the cap (E-097: 907 / 143). "A5-shaped" in E-086 and E-097 is to be read as this long-sided square (356 of 1 123 at n = 6 fail the strict test). Referee re-ran `--e078`, `5 --class 0` (identical) and `6 --class 0 --budget-sec 120` (116 rejecting parents, 0 violations).

**Reproduction.** `.venv/bin/python workshop/rounds/021/scholar_step7_entries.py --e078` (2 s); `timeout 10m .venv/bin/python workshop/rounds/021/scholar_step7_entries.py 5 --class 0` (60 s); `... 6 --class 0 --budget-sec 500`.

---

## E-098 — For the 18 split four-letter words of E-093 the one placement in the `444` orbit has a fixed right gap g (0 or 1) at n = 12..17 for 17 words, `3344` is the exception; lemma R alone reaches `333@0` from none of 45 word-n cases
*2026-10-01* · **`workshop/rounds/019/theorist_gaps.py n` (n = 12..16; referee also n = 17): g = 0 for `2224 2334 4556 4667 4778 4889`, g = 1 for `224x` (x >= 5) and `344x` (x >= 4), g independent of n; `3344` does not fit (right gap 7 at n = 16, 8 at n = 17; in-orbit placement at left gap 1). `theorist_rchain.py n` (n = 12, 13, 14, 16; 6+9+12+18 = 45 cases): lemma R, with every step filtered against `doubleMutation.rewritesOf`, stops at boundary shapes `4`, `4y`, `334`, `3 b (d+1)` (`357 368 379 38(10)`) that are themselves in the orbit, never at `333@0`; the BFS paths printed at n = 12, 14 (`theorist_split.py`) go through the `34@k <-> 403@(k-1)` shuttle (7..13 steps). R is valid only when the shortened interval does not swallow a relation on its left (the `3344` case; E-090's R test covered isolated runs).** · *workshop round 019, theorist, refereed by skeptic*

**Limits.** A relabelling of E-093's "last or second-to-last for 17 of 18": the 18 words are E-093's list, so the evidence is not independent of it; the new content is the n-independence of g, the R-terminals and "R alone does not reach `333@0`". `3344` is 17 of 18 plus an exception, not a rule at every n (its left-gap reading is a relabelling, not derived). Why only one placement per word (short shapes are in the orbit only at the boundary) is read from tables for n = 12..16, not proved. R-chains: n = 15 not run; the shuttle claim rests on n = 12, 14 BFS output. `3334`, `2455` not checked.

**Reproduction.** `for n in 12 13 14 15 16; do timeout 10m .venv/bin/python workshop/rounds/019/theorist_gaps.py $n; done` (about 15 s each); `for n in 12 13 14 16; do timeout 10m .venv/bin/python workshop/rounds/019/theorist_rchain.py $n; done`; `theorist_split.py 12`, `theorist_shapes.py`, `theorist_jlabel.py 12` likewise.

---

## E-097 — On the guarded walks at n = 5..7 and the E-080 family, dim ker is 1 at exactly one vertex of each of 1 050 rejecting parents (907 at n = 6, 143 at n = 7, all distinct), never above 1 per vertex, and no non-tilting step has dim ker 0
*2026-10-01* · **`workshop/rounds/019/experimentalist_kerhist.py`: `--e078` (75 tilting / 6 non-tilting; totals 3/2/1 occur only here), `5 --all` (30 300 steps, 0 non-tilting), `6 --class 0 --budget-sec 480` (83 591 tilting + 907 non-tilting), `7 --class 0 --budget-sec 480` (53 502 + 143); 0 disagreements between `tiltingPlus` and the Cartan congruence; per-vertex dim ker <= 1 throughout.** · *workshop round 019, experimentalist, refereed by theorist*

**Limits.** Fills the gap named in E-095's Limits (histogram of dim ker, distinct parents). "Tilting <=> dim ker 0" is E-095's identity read on more steps, not new content. "Per-vertex dim ker <= 1" is about the walks' parents (all A5-shaped, E-086; no shape check made), not the gate; "one bad vertex per parent" and "dim ker per vertex" are different quantities. n = 6, 7 counts depend on the 480 s cap (n = 6 907 here vs 696 in E-095, attributed to load, unchecked); n = 6 classes 1-3, n = 7 classes 1+ not run.

**Reproduction.** `.venv/bin/python workshop/rounds/019/experimentalist_kerhist.py --e078` (3 s); `... 5 --all` (82 s); `timeout 10m ... 6 --class 0 --budget-sec 480`; `timeout 10m ... 7 --class 0 --budget-sec 480`.

---

## E-096 — With checkpoint/resume the n = 8 class 2 depth-8 guarded walk completes under the fixed library: 24 316 expansions, 63 221 distinct algebras, 2 rejections, 0 key-moved steps; the 10 key-moved steps of E-086 are equal in count to the steps that now keep the key
*2026-10-01* · **`workshop/rounds/019/toolsmith_walk.py 8 --class 2 --depth 8 --budget-sec 480 --ckpt FILE` (two slices, 493 s + 208 s; checkpoint 38 MB kept outside the repository); over E-086's first 20 899 expansions: guard-tilt 89 189 now vs 89 179 + 10 key-moved before, noguard-NOTtilt and the rejection line identical, distinct 54 333 vs 54 326; the second rejection (path (17, 8, 5, 6, 8, 8, 2, 5), vertex 5, gate True, `tiltingPlus` False, guard-refused) not inspected. Resume equals uninterrupted `scholar_walk.py` byte-for-byte at n = 7 classes 0, 1 (depth 6) and, by the referee, class 2 (depth 5).** · *workshop round 019, toolsmith, refereed by scholar*

**Limits.** Closes E-092's loose end only for the n = 8 class 2 guarded walk, full depth 8 (the frontier is not closed; depth 9 not run), under the E-091 fix; it says nothing for other classes. The 10 key-moved steps are matched to the new steps by count (89 179 + 10 = 89 189), not by replaying the 10 E-086 parents; the +7 distinct algebras is unexplained. n = 8 resume equivalence rests on count agreement with E-086 (depth 1-7 lines identical), not on an n = 8 slice-vs-uninterrupted run. Referee did not re-run the depth-8 walk (about 11 min).

**Reproduction.** See E-092 for the uninterrupted walker; `timeout 10m .venv/bin/python workshop/rounds/019/toolsmith_walk.py 8 --class 2 --depth 8 --budget-sec 480 --ckpt /tmp/tw_n8c2.ckpt` (run twice); resume check: `workshop/rounds/019/toolsmith_walk_resume_check.txt`, recipe in `workshop/rounds/019/toolsmith.md`.

---

## E-095 — On every gate-admitted step tested (guarded BFS from the LNAs, n = 5..7) the Cartan congruence `R C R^T = Cartan(child)` fails exactly where `tiltingPlus` fails, and then the discrepancy is row k, off the diagonal, equal to minus the kernel dimension of the map `p -> (p beta)_beta`; no step disagrees
*2026-10-01* · **`workshop/rounds/018/scholar_cartan_vs_tilt.py` and `scholar_e078_diff.py`: 18 E-080-family algebras (75 tilting+congruent steps, 6 non-tilting and non-congruent), n = 5 both key classes closed (11 700 algebras, 30 300 steps, 0 non-tilting), n = 6 class 0 (65 914 / 696, stopped at 420 s), n = 7 class 0 (39 901 / 111, stopped at 420 s); 0 steps with tilting and congruence disagreeing; in all 807 non-tilting steps X - Y is row k off-diagonal and equals minus dim ker g_i (E-080 at n = 5, vertex d: a single entry -1 at (d, a)). All non-tilting steps are guard-refused.** · *workshop round 018, scholar, refereed by experimentalist*

**Limits.** An observation on guarded-walk steps, not a theorem: the walks are not independent (all rejecting parents of the A5 shape, E-086), and the distribution of dim ker g_i and the number of distinct parents were not reported, so "equals minus dim ker" may be shown only for dimension 1. The n = 6, 7 counts depend on the 420 s wall-clock cap (referee's n = 7 rerun: 24 187 algebras, 44 241 / 120, same pattern, 0 disagreements). The `illegal` and `dim` buckets of the script were 0. The derivation (`chi(P_i, T^+_k) = dim coker g_i - dim ker g_i`) is a sketch and its step "the rewrite's (k, i) entry is dim coker g_i" is read off the data, not from step 7 of `procedure.mutateAtVertex`; the diagonal and column-k entries are not covered; no independent End(T). The n = 8 class 2 steps of E-087 are not re-run (E-092). Consequence, as far as it survives: E-087's congruence is not a second, independent piece of evidence against non-tilting steps; on tilting steps it checks the rewrite, which `tiltingPlus` cannot.

**Reproduction.** `.venv/bin/python workshop/rounds/018/scholar_cartan_vs_tilt.py --e078` (3 s); `... 5 --all` (86 s); `... 6 --class 0 --budget-sec 420`; `... 7 --class 0 --budget-sec 420`; `.venv/bin/python workshop/rounds/018/scholar_e078_diff.py`.

---

## E-094 — At n = 8 (six LNAs, path length <= 5) all 2376 cord members carry a sum (commutativity) relation and no member is monomial; `MONO=1` finds no monomial cord member for 6 of 14 LNAs with cords at n = 5 (depth 7) and 1 of 5 at n = 4 (depth 8); the filter is positive on a hand-built monomial cord seed
*2026-10-01* · **`workshop/rounds/018/maverick_producer.py 8 5 4 9 10 11 12 13` (2376 members: 2298 with one cycle, 78 with two; sum-relation shapes 2+2 1642, 3+2 358, 2+3 190, 4+2 114, ...; 0 monomial-only); `MONO=1 workshop/rounds/015/toolsmith_cords.py` at n = 4 L = 8 and n = 5 L = 7 (0 members); `maverick_filtercheck.py 5` (4 members from a hand-built monomial seed); `maverick_monocord.py 5`.** · *workshop round 018, maverick, refereed by skeptic*

**Limits.** The n <= 5 negatives are informative only for the LNAs that have cords at all (6 of 14 at n = 5, 1 of 5 at n = 4); the rest have none under any filter. n = 8 is depth 5, shallower than the depth 6 at which E-089 first found its n = 8 sum-cord controls, so "no monomial cord near the LNAs" is not excluded at greater depth. "Cycle covered by a sum relation" is a union-of-supports test and does not show the cycle is one relation's commutativity cycle (78 two-cycle members). The heuristic "a cord needs a sum relation" is still unproved and still has no positive MONO control at n = 8; the Coxeter polynomial cannot test it (15 of 42 and 190 of 736 monomial unicyclic algebras at n = 4, 5 share a polynomial with an LNA). The filter control seed is not LNA-like ("ILLEGAL RELATION" on several mutations). The E-078 candidates are monomial quipus with cords, the control members have sum cords: the two differ in kind (speculation).

**Reproduction.** `timeout 10m .venv/bin/python workshop/rounds/018/maverick_producer.py 8 5 4 9 10 11 12 13` (2.5-5 min); `MONO=1 timeout 10m .venv/bin/python workshop/rounds/015/toolsmith_cords.py 5 7 0 1 0 100 --plan`; `MONO=1 timeout 5m .venv/bin/python workshop/rounds/018/maverick_filtercheck.py 5`.

---

## E-093 — At n = 12..17, among 4-letter words (letters <= 9, a 4, at least 4 placements) 6, 9, 12, 15, 18, 18 are split across the `444` orbit, each with exactly one placement in it; `3334` and `2455` have no placement in it; E-088's "0 partial" is vacuous for merged words
*2026-10-01* · **`workshop/rounds/018/skeptic_rowset16.py N 4 0`, N = 12..17 (|S| = 1410, 2386, 3767, 5648, 8134, 11340; words 20, 35, 56, 84, 120, 120; all-in 5, 10, 13, 16, 19, 19; all-out 9, 16, 31, 53, 83, 83; split 6, 9, 12, 15, 18, 18; about 12 s each); n = 16 split words 2224 2245-2249 2334 3344 3444 3445-3449 4556 4667 4778 4889.** · *workshop round 018, skeptic, refereed by theorist*

**Limits.** The quantifier is restricted to letters <= 9 and words with at least 4 placements; the 120 plateau is the number of such words once n >= 16, not a bound on a sum. The n = 16 and n = 17 split lists are the same family, so they are not independent evidence. The one placement in the orbit is the last or second-to-last for 17 of the 18 (`3344` the exception): descriptive, no rule derived. The walked n = 16 run covers 55 words (about 46% of the list) and agrees with the fast run; the other placements of split words are not classified. The 446-orbit of `3334` is identified with E-090's `235`-type orbit by size only. "Merged" words have all placements in one orbit, so "all in S or none" is true for them by definition (E-088's content is the in-S count).

**Reproduction.** `timeout 10m .venv/bin/python workshop/rounds/018/skeptic_rowset16.py 16 4 0` (12 s); `.venv/bin/python workshop/rounds/018/skeptic_partial_where.py 16`.

---

## E-092 — With the full-reduction `reduceAgainstPivots` the E-086 walks give the same counts as the E-086 files in every class that could be re-run (n = 7 classes 0-2, n = 8 classes 0-1, n = 9 classes 0-3); the 10 n = 8 class 2 "key moved" steps lie past the part of depth 8 that fits in 10 minutes, so the loose end is neither reproduced nor refuted by the walk
*2026-10-01* · **`workshop/rounds/017/experimentalist_walk.py` (the E-086 walk `workshop/rounds/014/scholar_walk.py` run with the E-087 full reduction monkeypatched in, same arguments, `--stop-on-reject`, 540-585 s budgets): rejections (gate True, `tiltingPlus` False) 8/4/6 at n = 7, 4/14 at n = 8 classes 0/1, 8/4/12/12 at n = 9; the "guard-admitted and failing" row absent everywhere (about 2.2e5 guard-admitted steps in the re-run walks); summary lines identical to the E-086 files (referee diffed the saved outputs and re-ran n = 7 class 0). n = 8 class 2: 1 rejection, 0 key-moved steps, but stopped at 17 058 of 20 899 depth-8 expansions, before the 10 steps of E-086 (past expansion 16 500).** · *workshop round 017, experimentalist, refereed by scholar*

**Limits.** Only the comparison against the saved E-086 files counts: the "unpatched control" of n = 8 class 2 (cap 16 500) and the "1.3 x time" figure are void, since the library was patched by the toolsmith in the same round (E-091) and the control ran the patched library (referee). The "3.2e5 guard-admitted" of the submission is about 2.2e5 by its own table. Every walk is stopped on rejection or budget, as in E-086; nothing at n >= 10. The loose end of E-086 still rests on E-087's replay of the 10 saved parents. A full depth-8 run (about 15 min, one process) is not made; the experimentalist proposes it for `OVERNIGHT.md` (not added: it fits one 10-minute-limit command only with a checkpoint, toolsmith first).

**Reproduction.** `timeout 10m .venv/bin/python workshop/rounds/017/experimentalist_walk.py 7 --class 0 --stop-on-reject --budget-sec 540` (seconds); `... 8 --class 0 --stop-on-reject --depth 8 --budget-sec 570` (about 1 min); n = 8 class 2: `... 8 --class 2 --stop-on-reject --depth 8 --budget-sec 585` (partial); outputs `experimentalist_walk_n{7,8,9}_c*.txt`.

---

## E-091 — `arrowPaths.reduceAgainstPivots` is now a normal form (unit test that fails on the old code), and `MONO=1` at n = 8, L = 6 finds no monomial cord member for the six walked LNAs that carry the non-monomial ones
*2026-10-01* · **Library patch: the loop of `reduceAgainstPivots` moves a non-pivot head to the residue and continues with the tail, so the residue has no pivot column (E-087's defect). `tests/test_procedure.py::test_reduce_against_pivots_is_a_normal_form` fails on the old code (referee stashed the patch); touched test files 42 passed, 1 xfailed, six importing test files 552 passed (referee); the E-087 pair has equal residues (`workshop/rounds/015/theorist_step7.py`); n = 8, L = 5, LNA 4 non-`MONO` gives the same 300 cord members and histogram as round 015. `MONO=1 workshop/rounds/015/toolsmith_cords.py 8 6 1 1 I I --plan` for LNA index I = 4, 9, 10, 11, 12, 13: 0 members each, walks 200-315 s with six in parallel (the referee re-ran LNA 11, 61 s alone).** · *workshop round 017, toolsmith, refereed by skeptic*

**Limits.** Canonicity (congruent implies equal residue) assumes the pivots span the whole ideal in the block; the test covers an abstract case and a commutative square, and the real-ideal half passes on the old code too. The `MONO` negative is over six LNAs among those walked (LNAs 16..428 not walked at L = 5 or 6), a plan over visited quivers and not a search from a candidate, and no run shows `MONO=1` returning a nonzero count anywhere (no positive control); "why none exist" (a cord needs a sum relation) is a heuristic. The E-086 counts under the patch are E-092. E-089's wording "MONO=1 not run" at n = 8 is superseded for these six LNAs.

**Reproduction.** `timeout 10m .venv/bin/python -m pytest -q tests/test_procedure.py -m "not slow"`; `MONO=1 timeout 10m .venv/bin/python workshop/rounds/015/toolsmith_cords.py 8 6 1 1 11 11 --plan`; outputs `workshop/rounds/017/toolsmith_mono_n8_L6_lna*.txt`, `toolsmith_nomono_n8_L5_lna4.txt`.

---

## E-090 — Every interior placement of `3334` and `2455` is one double mutation from `35` (lemma R, `(a,b,b,d) -> (a-1,b,d+1)`), so they lie in the class of `333@1`, never of `333@0` (the `444` orbit); at n = 12..17 the `444` orbit holds `333@0` and the small `235/255/455` orbit holds `333@1`
*2026-10-01* · **`workshop/rounds/017/theorist_rrule.py N` against `doubleMutation.rewritesOf`: four-run 250 of 250 and three-run 119 of 119 at n = 14 (a in 3..b, b <= 7 or 8, d <= 9), 77 of 77 at n = 12; `a = 2` not tested (not an LNA row). `theorist_label.py N` (n = 12..16) labels each closed orbit by the offsets `J` of `333@o'` it holds: `J = {0, n-6}` for `34, 444, 2234, 2444, 4445`, `J = {1, n-7}` for `35, 55, 235, 255, 455, 2455, 3334` (sizes 447/320/763/516 at n = 13/14/15/16; n = 13: 2386 vs 447); referee reproduced n = 13, 15 and added n = 17 (`3334` size 1191, `J = {1,10}`, all 10 placements; `444` 11340, `J = {0,11}`) and the fold of class `3x` (x - 4) at x = 8, 9.** · *workshop round 017, theorist, refereed by skeptic*

**Limits.** Lemma R is verified by exhaustion over the stated bounded range against the rewrite engine, not proved (the submission's "proof" kind overstates it). "Class 0 differs from class 1" is a statement about this move set only, not an invariant or a derived-inequivalence proof. `k(33x) = 2x` is E-067's argument; the new part is the end link `3x@0 -> 33(x-1)@0`, seen on one labelled path (n = 13, x = 5). Letters >= 6, x >= 10 and the parity shadows are not explained. Explains E-085/E-088's `3334`, `2455` outside the `444` orbit.

**Reproduction.** `timeout 10m .venv/bin/python workshop/rounds/017/theorist_rrule.py 14`; `for n in 12 13 14 15 16; do timeout 10m .venv/bin/python workshop/rounds/017/theorist_label.py $n; done`; `timeout 10m .venv/bin/python workshop/rounds/017/theorist_class.py 13 34 35 36 37 55 235 455 2455 3334 444 2244`.

---

## E-089 — An n = 8 control with cords (8 and 9 arrows) and commutativity relations finds its source LNA at depth 6 in 2 of 2 and at depth 5 in 0 of 2, at 5.7e4-6.2e4 nodes, the size of the n = 9 negatives; no monomial cord member was found at n = 6, 7
*2026-10-01* · **`workshop/rounds/015/toolsmith_cords.py` (a raw visitor over the walk from an LNA, instead of `reachedQuipuAlgebras`, which keeps only quipu trees with monomial relations and so had no cords at all, E-084). Members from LNA 000300 (index 10; member A: 9 arrows, 2 relations) and LNA 000030 (index 4; member B: 8 arrows, 1 relation) at path length 6; search both directions, canonical-key node count. Depth 6: found in both (A 56 886 nodes / 6 157 distinct, 246 s; B 61 772 / 5 225, 247 s). Depth 5: not found in either (12 112 / 2 199; 12 851 / 1 990). Cord members at n = 8, L = 5 exist only for LNAs 4, 9, 10, 11, 12, 13 (those with a "3" early in the sequence), 9-arrow members only from 10, 11, 13; at L = 6 LNA 10 has 736 members, LNA 4 has 770. n = 6 smoke test (`BOTH=1 ... 6 4 1 2 4 4`): found at depth 4 in 2 of 2; at depth 3 one not found, one found through a relabelled copy that is nearer. `MONO=1` at n = 6 (13 LNAs, L = 5) finds 0 cord members; in the raw visitor at n = 7 (LNAs 0-6, depth 5) no node with arrows >= n has a monomial relation.** *Workshop round 015, toolsmith, refereed by maverick*

**Limits.** Every cord member the walk produces has a relation that is a sum of two paths (commutativity squares), while the n = 9 candidates are monomial quipus with 2-3 cords, so this controls the search on sum-relation cords, not on the class of the E-078 candidates; "no monomial cord member" is checked at n = 6, 7 only (not n = 8, `MONO=1` not run). Two members of 736 and 770, two LNAs of 429; one 9-arrow member only (a second from LNA 10 hit the 10-minute cap). Members are keyed by labelled algebra, so "found at L and not at L - 1" is not the shortest-path statement: the n = 6 smoke test has a relabelled copy found one step nearer. The referee reproduced the n = 6 test and the `MONO=1` plan, and checked member A's n = 8 output file against the table; the member B and n = 8 depth-5 searches were not re-run. Replaces the "no cords" limit of E-084: that was a property of the enumerator, not of the walk. Does not show that the E-078 negatives are not explained by blindness to monomial cords.

**Reproduction.** `timeout 10m .venv/bin/python workshop/rounds/015/toolsmith_cords.py 8 5 1 1 0 15 --plan` (about 5 min); `BOTH=1 timeout 10m .venv/bin/python workshop/rounds/015/toolsmith_cords.py 8 6 1 2 10 10` (member A, about 8 min); `BOTH=1 timeout 10m ... 8 6 1 1 4 4` (member B); `BOTH=1 timeout 8m ... 6 4 1 2 4 4` (5 s); `MONO=1 timeout 4m ... 6 5 1 1 0 12 --plan`; `timeout 10m .venv/bin/python workshop/rounds/015/toolsmith_survey.py 8 6 0 0` (3 min). Outputs `toolsmith_cords_*.txt`, `toolsmith_survey_lna0.txt`.

---

## E-088 — At n = 12..15 every 3- and 4-letter word the earlier scans called merged has all its placements inside the row set of the `444` orbit or none (0 partial), and E-077's "20 of 25" at n = 14 is not reproducible (11 of 25)
*2026-10-01* · **`workshop/rounds/015/skeptic_rowset.py N` for N = 12..15 (about 1 min together): S = row set of the closed `444` orbit (1 410 / 2 386 / 3 767 / 5 648 rows); for each word listed merged by `rounds/013/skeptic_orbscan_n*.txt` and `rounds/014/experimentalist_orbscan4_n*.txt`, the start row of each placement is in S (then its orbit is S) or not (then the orbit is walked and intersected with S). 3-letter words in S / outside: 7/6, 9/10, 11/14, 13/18; 4-letter: 5/0, 10/2, 13/2, 16/4; partial: 0 at every n. At n = 14 the scan has 25 merged words, 11 in S (`234 244 346 444 445 446 447 448 456 467 478`), 886:3, 491:3, 11820:3 and five singleton orbits. The 4-letter words outside S (`2455 3334` at n = 13, 15; `2457 2466` at 14; `2457 2477` at 15) have orbits of the same size as small 3-letter merged orbits (447/763, 1636/2290, 886, 881): same size only, not compared as sets.** *Workshop round 015, skeptic, refereed by experimentalist*

**Limits.** "Every merged word" means every word the round-013/014 scans called merged; the lists were not re-derived. "Start row in S implies orbit = S" rests on the `444` orbit being closed under the limit 300 000 (asserted, held). Closes E-085's "row sets not compared" for n = 12, 14, 15 (and confirms n = 13); n = 17 is still sizes only. One orbit per n, so no rate of a letter effect (as E-081). E-077's "20 of 25" cannot be recovered from saved data: the round-010 output records the orbit size (column 5), not an id, and gives 11 for 3767 too; the only natural 20 is 25 minus the 5 single-word orbits, which is a guess. The referee reproduced all four output files byte-identically and recounted n = 14.

**Reproduction.** `for n in 12 13 14 15; do timeout 10m .venv/bin/python workshop/rounds/015/skeptic_rowset.py $n; done` (about 1 min wall in parallel); `awk '$3=="merged"{c[$6]++} END{for(k in c)print k,c[k]}' workshop/rounds/013/skeptic_orbscan_n14.txt`; outputs `skeptic_rowset_n{12..15}.txt`.

---

## E-087 — The n = 8 class 2 loose end of E-086 is a defect of the mutation rewrite, not of `tiltingPlus`: `arrowPaths.reduceAgainstPivots` is not a normal form, and the Cartan congruence fails on all 11 replayed rejecting parents (n = 7, 8, 9), agreeing with `tiltingPlus`
*2026-10-01* · **`workshop/rounds/015/theorist_cartan.py N C` (Cartan matrix R C R^T predicted for the mutated vertex against the child's, from the replayed parents of E-086): the predicted matrix has an entry -1 and the child's key differs in all 11 rejecting parents (n = 7 class 0: 5, n = 8 class 2: 1, n = 9 class 0: 5). The 10 n = 8 class 2 steps with gate True, `tiltingPlus` True and key moved (7 distinct parents; 6 of 10 lines have one pair of parallel arrows, 4 none): `tiltingPlus` is right (R C R^T is the Cartan matrix of End(T)); the child is one dimension too big at one or two Cartan entries, because step 7 of `procedure.mutateAtVertex` solves `_kernelOverIdeal` on the residues of `reduceAgainstPivots`, which reduces only while the head is a pivot. A congruent pair in n = 8 class 2, parent 1: a = 1>2>7 and b = -1>5>6>7 have `isInIdeal(a - b)` True (a - b = 1>5>7') but residues {-1567, +157'} and {-1567}; the kernel at target 7 is empty. With a full reduction (monkeypatch, `theorist_fix.py`, library untouched) all 10 steps give a congruent Cartan matrix and the parent's key, and the rejections of n = 7, 8, 9 class 0 stay rejected.** *Workshop round 015, theorist, refereed by skeptic*

**Update (round 017).** The fix is in the library (E-091) and the E-086 walks re-run under it give the same counts where comparable (E-092); the n = 8 class 2 walk was too short to reach the 10 steps.

**Limits.** Shown on the 10 steps of one saved file and the 3 rejection sets; how often the defect fires elsewhere is unknown (the other 13 sampled classes of E-086 recorded no such step). E-086's counts (rejections, about 1.3e6 guard-admitted steps) were produced with the unpatched rewrite, so children that depended on a missing relation may have been wrong; not re-run. "Does not change anything else" is checked only on the fast `arrowPaths`/`procedure` tests (referee: 23 passed, 1 xfailed, identical patched and unpatched; the author wrote 24 passed) and these parents; the slow mutation tests and BFS were not run under the patch. Whether the rank step of `tiltingPlus` also uses non-canonical residues is untested. That R C R^T is the Cartan matrix of End(T) in the vacuous case rests on Ladkani 2.3(c), not independently verified. No unit test added and no library change made: the fix is a request to the toolsmith. The referee reproduced the congruent pair, the n = 8 class 2 output and the three rejection sets; `theorist_cartan.py`, `_detail.py` and `_child.py` were not re-run.

**Reproduction.** `timeout 10m .venv/bin/python workshop/rounds/015/theorist_cartan.py 8 2` (also `7 0`, `9 0`); `.venv/bin/python workshop/rounds/015/theorist_step7.py` (5 s); `.venv/bin/python workshop/rounds/015/theorist_fix.py 8 2` (also `7 0`, `8 0`; 4 s); `theorist_detail.py`, `theorist_child.py`; outputs saved beside them.

---

## E-086 — Guarded walks from LNAs reach gate-admitted parents where `tiltingPlus` is False, at n = 6 (distance 8) and in each of 10 sampled classes at n = 7, 8, 9 (distance 5-7); the Coxeter guard refuses every such step, and none of about 1.3e6 guard-admitted steps fails `tiltingPlus`
*2026-10-01* · **`workshop/rounds/014/scholar_walk.py N --class C --stop-on-reject` (BFS over distinct algebras by `canonicalKey`, from the LNAs and relation duals of length n, one Coxeter-key class at a time, steps taken only when the gate admits and the key is unchanged) at n = 6, class 0 (5 616 algebras, 23 s): 8 rejecting parents at distance 8 (gate True, `tiltingPlus` False, child key != base), 9 993 guard-admitted steps all `tiltingPlus` True, 0 admitted-but-failing. n = 7 classes 0-2 (first rejection at distance 5, 6, 6), n = 8 classes 0-2 (6, 6, 7), n = 9 classes 0-3 (5, 6, 6, 6): rejections in all 10, every one also refused by the guard. n = 5 closes (11 700 algebras, 2 classes): no rejection. n = 6 classes 1-3: none to depth 11, 12, 15 (open, 119k-125k algebras). `scholar_replay.py 7 0` rebuilds the n = 7 path (4, 7, 5, 7, 5): every prefix step admitted with the key unchanged, then gate True, `tiltingPlus` False. The reached rejecting parents carry the shape of E-080 (commutative square into a vertex with one outgoing arrow); E-080's own algebra is not reached. New test `tests/test_gate_without_tilting.py` (2 tests).** *Workshop round 014, scholar, refereed by skeptic*

**Limits.** Referee reproduced the n = 6 rejection, the n = 7 replay and the test; the 540 s runs and the n = 7..9 sweep were read from saved outputs. Supersedes E-059's "there is none" and E-057's depth-limited "gate = guard": those stopped at depths short of 8 (n = 6) and 5 (n = 7). Stopped at the first rejecting level, so no count of rejections per n; n = 9 is 4 of 19 classes. "All have the A5 shape" was read from the rejecting parents inspected, not checked by script for all classes, and non-tilting rests on `tiltingPlus` alone (no independent Cartan congruence for the replayed parents). "Guard refuses every rejection" is nearly forced, since a non-tilting step usually moves the Coxeter polynomial; the evidence that matters is the 0 of about 1.3e6 guard-admitted failures (that total sums runs of different length; the table row at n = 6 uses the first-level run). *[Round 015, E-087: this loose end is a defect of `reduceAgainstPivots` in the rewrite, not a gap in `tiltingPlus`; the counts of this entry were made with the unpatched rewrite and are not re-run.]* Loose end: n = 8 class 2 has 10 steps with gate True, `tiltingPlus` True and the key moved (parallel arrows or duplicated relations), so `tiltingPlus` is not shown complete there and "the guard is redundant" is not established. The gate is unsound at n <= 9, not the guarded walk. `isTilting` stays unpromoted (STEERING round 011, q1: a gate-admitted rejection from a *guarded walk* is what was asked; this is gate-admitted, guard-refused).

**Reproduction.** `timeout 10m .venv/bin/python workshop/rounds/014/scholar_walk.py 6 --class 0 --stop-on-reject` (23 s); `.venv/bin/python workshop/rounds/014/scholar_replay.py 7 0` (1.4 s); `.venv/bin/python -m pytest -q tests/test_gate_without_tilting.py`; sweep `workshop/rounds/014/scholar_sweep.sh`; outputs `scholar_walk_n*_c*.txt`.

---

## E-085 — Saved n = 17 run: `5046` and `5056` each have two closed orbits (122 673 rows at even offsets, 54 266 at odd); the 4-letter words with a 4 at n = 12..15 add members to the one big merged orbit, whose size equals that of the `444` orbit
*2026-10-01* · **`batch.py orbits 17 --cores 5046` and `--cores 5056` (5 m 36 s and 5 m 32 s, run in parallel, shared ledger): both words have orbit {0,2,4,6} of 122 673 rows and {1,3,5,7} of 54 266, no pairs, each closed under mirror, limit 1 500 000; saved as `experimentalist_n17_5046.txt`, `_5056.txt`. 4-letter scan (letters 1..9, nondecreasing, containing a 4, >= 4 placements, middle-offset orbit, reduced walk, limit 300 000): words 20 / 35 / 56 / 84 at n = 12..15, merged 5 / 12 / 15 / 20, one orbit holding 5 / 10 / 13 / 16 of them, of size 1 410 / 2 386 / 3 767 / 5 648 (the `444` orbit sizes of E-081); the rest are small orbits (`3334`, `2455` at n = 13, 15; `2457`, `2466`, `2477`).** *Workshop round 014, experimentalist, refereed by theorist*

**Limits.** Confirms E-082 at n = 17 (and lifts its "`5056` not re-run, no saved output"); a slice of E-077/E-081 for 4-letter words. The two n = 17 runs share one ledger, so the agreement of the words is not two independent computations; row sets were not compared, only sizes. "Same orbit as `444`" is by row membership at n = 13 only (referee: `234 2234 2244 2444 2445 4445 2346` inside, `3334` and `2455` outside); at n = 12, 14, 15 it rests on equal size. "Rigid" covers both words split over several orbits and words whose middle orbit lacks some placements; not separated. Referee re-ran the scan at n = 12, 13 byte-identical and recounted n = 12..15; did not recompute n = 17. As in E-081, the count is one event per n, not a rate of a letter effect. Not run: n = 16, words without a 4, `--max-word 5`.

**Reproduction.** `timeout 10m .venv/bin/python batch.py orbits 17 --cores 5046,5056 --plan`; `timeout 10m .venv/bin/python batch.py orbits 17 --cores 5046` (5.5 min; also `5056`); `for n in 12 13 14 15; do timeout 10m .venv/bin/python workshop/rounds/014/experimentalist_orbscan4.py $n; done` (9 s, 16 s, 58 s, 3 m 10 s); `.venv/bin/python workshop/rounds/014/experimentalist_orbstats4.py`.

---

## E-084 — An n = 8 control with relation-bearing sources finds its source LNA in every run at its own depth and in none one step short, at 7e3-4e4 nodes at depth 6; no member has cords
*2026-10-01* · **`workshop/rounds/014/maverick_control8.py` (extends the round-013 control with a minimum-relations argument; members rebuilt from the certificate): depth 5, 12 members with 1 relation (two per LNA 0-5, the deterministic head of the sort by fewest relations then fewest arrows): source found 12 of 12 (4 052-8 880 nodes), 0 of 12 at depth 4. Depth 6, LNA 0, 1, 2 (1 relation): found, 19 417 / 26 237 / 38 516 nodes (46-97 s); LNA 0 with 4 relations (one member, `HIGH=1`): found, 6 857 nodes; the 1-relation member of LNA 0 at depth 5: not found (4 573 nodes). Member counts at L = 6 (relations >= 1): LNA 0: 835 (1 rel 214, 2 rels 383, 3 rels 224, 4 rels 14), LNA 2: 423.** *Workshop round 014, maverick, refereed by toolsmith*

**Limits.** The members are the deterministic head of a sort, not a sample: every one has 7 arrows on 8 vertices, so none has cords, which the n = 9 candidates (2-3 cords) do. So it controls inverse-move handling for relation-bearing starts (E-071), not whether depth 6 reaches a class with cords. Node counts use the same semantics as `toolsmith_verify.py` (referee checked). Size comparison: n = 9 negatives (50 476-62 888 nodes, E-083) are 1.3-3.2 times the 1-relation n = 8 depth-6 controls and 7-9 times the one 4-relation control; the relation-richest control is the smallest (one member, so "relations restrict mutation" is a guess). Extrapolations (depth 7 about 1e5 nodes at n = 8; about 30 h for all 429 LNAs) are not results. The referee re-ran LNA 0 at L = 6 identically (3 m 19 s). Only LNAs 0-5 (L = 5) and 0-2 (L = 6) run. Narrows E-083's "non-hereditary source" limit; the cords limit stays open.

**Reproduction.** `timeout 10m .venv/bin/python workshop/rounds/014/maverick_control8.py 8 6 6 1 1 0 0` (3.5 min); `SHORT=1` same for depth 5; `HIGH=1` for the 4-relation member; L = 5: `... 8 5 5 1 2 0 5`; outputs `maverick_control8_L*.txt`.

---

## E-083 — The n = 9 depth-6 negatives of E-078 are full walks of 50 476 to 62 888 nodes (4 of the 16 candidates measured); an n = 7 depth-6 control finds its source LNA 16 of 16 (0 of 4 at depth 5)
*2026-10-01* · **`workshop/rounds/013/toolsmith_verify.py` (the round-010 script with a node count and a count of distinct E-042 keys on each `reached` line) gives, at n = 9, depth 6, K = 4, candidates 0, 5, 9, 13: `reached []`, nodes 50 476 / 62 888 / 62 165 / 55 247, distinct 4 437 / 7 074 / 6 395 / 5 683 (263-398 s with other jobs running). Candidate 0 at depth 3, 4: 345 / 166, 1 853 / 518 (reproduced by the referee). Per-step node growth about 5.2 (1 853 -> 50 476 over two steps is about 27x), so depth 7 is about 2.6e5 to 3.4e5 nodes, 25-30 min per candidate, consistent with E-078. Control at n = 7, depth 6: members of classes at recorded path length exactly 6 from an LNA (0 to 2 relations, mostly hereditary) return their source LNA in 16 of 16 searches (3 540 to 16 894 nodes), and in 0 of 4 at depth 5 (1 049 to 4 559 nodes).** *Workshop round 013, toolsmith, refereed by theorist*

**Limits.** A node count shows the search ran, not that it was sufficient: the n = 9 candidates (1-2 relations, 2-3 cords) are not matched in structure to the cheap control members, branching grows with n, and no n = 9 class member is known within 6 steps, so the control tests inverse-move handling (E-071) and does not show a depth-6 ball can meet an n = 9 class with no hereditary member. The comparison "3 to 4 times the nodes of the larger n = 7 controls" does not carry over to coverage. 4 of 16 candidates measured. The first control run (LNAs 0-3, 4 of the 16) has no saved output; those four rows are covered by the depth-5 negative on the same members and the depth-4 regeneration only. `distinct` counts keys and is a lower bound on classes if keys collide (not audited). LNAs 10+ at n = 7 not run.

**Reproduction.** `timeout 10m .venv/bin/python workshop/rounds/013/toolsmith_verify.py 9 6 4 -1 --cand 0` (263 s; also `--cand 5 9 13`); `.venv/bin/python workshop/rounds/013/toolsmith_verify.py 9 4 1 -1 --cand 0` (8 s); `timeout 10m .venv/bin/python workshop/rounds/013/toolsmith_control.py 7 6 6 2 4 9` (about 9.5 min, 12 of 12); `SHORT=1 timeout 10m .venv/bin/python workshop/rounds/013/toolsmith_control.py 7 6 6 1 0 3` (depth 5, 0 of 4).

---

## E-082 — `3a`@o is joined to `3a`@(o+2) by a shortest path of a - 1 moves for a = 5..12, and `4@0 -> 3@1` is a single anchored table rule; `5046`, `5056` have two closed orbits (even and odd offsets) of different sizes at n = 17; no invariant separating P from Q is found
*2026-10-01* · **In the reduced guarded walk (BFS over the table rules, edge and double moves, with a 2-arrow spectator added then stripped) `3a`@0 -> `3a`@2 takes a - 1 moves for a = 5..9 (`35` at n = 12, 14, 16; `36` n = 13; `37` n = 15; `38` n = 16; `39` n = 17; `35`@1 -> `35`@3 at n = 12), and a referee found 9, 10, 11 moves for a = 10, 11, 12 (n = 18, 19, 20). The path: add the spectator, one move `3a@0 + 2 -> a@1 + 3@(a-1)` (table rule for a = 5, 6; double `[2,2]` for a >= 7), then doubles `[t,t]` for t = a-1, ..., 3; for `35` at n = 12 this is `3500000000, 0500300000, 0403330000, 0333400000, 0035000000`. So P (orbit of `3@2`/`3@3`) and Q (of `5@0`/`6@0`) of E-079 are each closed under offset shifts by 2. `4@0 -> 3@1` at n = 12 is one move, the anchored rule `(4,((0,4),),((1,3),),(1,-3,-4))`; the only table rules with a lone relation of more than two arrows on the left are four of width 4, so at n = 12 `k@0` (k = 5, 6, 7) has 2 neighbours and `4@0` has 5. `5@0` has a closed orbit of 148 rows (n = 12) without `3@2`. For `5046`, `5056` at n = 13, 15, 17: two closed reduced orbits (even / odd offsets, same row sets for both words, one Coxeter key), sizes 4217 / 2116, 18157 / 8794, 122 673 / 54 266; the sizes differ, so the mirror cannot swap them and the two words are key-coarser at n = 17 (for these words only). `5046`@0 -> `5046`@2 at n = 13 takes 7 doubles.** *Workshop round 013, theorist, refereed by skeptic*

**Limits.** The paths are shortest paths in the author's own move set; no independent check that each double `[t,t]` is a valid equivalence beyond the move table. "a - 1" is read off a = 5..12, not proved. No proof, and no invariant, that a shift by 1 is impossible: no relation count, letter range, letter sum, GF(2) functional or Smith form separates P from Q, so "parity class" names two orbits. The neighbour counts of `k@0` are for n = 12 only. The n = 17 orbit sizes of `5046`/`5056` come from one run each (about 3.5 min); no output file was saved. The referee later re-ran `5046` at n = 17 (3 m 55 s) and matched it (122 673 rows at offsets 0,2,4,6; 54 266 at 1,3,5,7; one key class); `5056` at n = 17 was not re-run. The n = 13 and 15 sizes and the 7-move path were reproduced. The other 137 cores at n = 17 were not run.

**Reproduction.** `.venv/bin/python workshop/rounds/013/theorist_path.py 12 35 0 35 2` (also `13 36 0 36 2`, `15 37 0 37 2`, `17 39 0 39 2`, `13 5046 0 5046 2`, `12 4 0 3 1`, `12 5 0 3 2`; seconds each); `.venv/bin/python workshop/rounds/013/theorist_k0moves.py 12 3 7`; `.venv/bin/python workshop/rounds/013/theorist_orbitstats.py 12`; `timeout 10m .venv/bin/python workshop/rounds/011/theorist_word.py 17 5046` (about 3.5 min); `.venv/bin/python workshop/rounds/013/theorist_size.py 15 5046 0 100000`.

---

## E-081 — Counted by orbit, the 3-letter merged words at n = 12..15 lie in one big orbit per n (the `444` orbit, 7, 9, 11, 13 merged words), which holds both `34`-words (`234`, `346`) and 4-no-`34` words, so the data cannot separate "letter 4" from "collapse to `34`"
*2026-10-01* · **Rerunning E-077's scan (nondecreasing 3-letter words, letters 1..9, at least 4 interior offsets, n = 12..15; 291 word-cells after dropping the 4 size-1 cells `222`; 84 merged) with each word's orbit recorded: at each n exactly one big merged orbit, the one of `444`, holding 7/8, 9/12, 11/16, 13/19 of the merged words containing a 4 (the `34`-words `234`, `346` 2/2 at each n; the rest `244 444 445 446 447 448 449 456 467 478 489`). The other merged orbits are small (1 to 3 words) and mostly hold a 2 (`{236,266,466}`, `{235,255,455}`, `{237,277,477}`, `{238,288,488}`, `{239,299,499}`) or carry the three no-4-no-2 merges of E-077 with 4-words as orbit-mates (`{458,468,568}`, `{459,479,679}`); `233 255 266 277 288 457` are single-word merged orbits. `344 345 347 348 349` are rigid at n = 14, 15. Pooled over the four n (an orbit counted once per n), merged words / total: contains `34` 8/26, 4 without `34` 47/74, no 4 with a 2 26/70, no 4 no 2 3/121.** *Workshop round 013, skeptic, refereed by experimentalist*

**Limits.** This sharpens E-077; it does not refute its observation that `444` is the only merged `aaa` and that merged words with no 2 are almost all in the `444` orbit. The 55/100 against 3/121 contrast is largely one orbit's size, not a rate of a letter property. The orbit of a word is the orbit at its middle offset only, so "orbits hosting a word" is a convention for rigid words; the big orbit is counted once per n, so pooled orbit rows are not independent. The count here is 11 of the 25 merged words at n = 14 in orbit 3767; E-077's Limits say 20 of 25 and the two are not reconciled (the referee re-ran the scan with identical output; E-077 may have counted something else). `34` is neither sufficient nor necessary for merging. The `{4aa, 2aa}` pattern is listed, not tested. 3-letter words only, n = 12..15, no zeros, no n >= 16.

**Reproduction.** `for n in 12 13 14 15; do timeout 10m .venv/bin/python workshop/rounds/013/skeptic_orbscan.py $n; done` (about 5 min); `.venv/bin/python workshop/rounds/013/skeptic_orbstats.py` (seconds); outputs `skeptic_orbscan_n12..15.txt`, `skeptic_orbstats_out.txt`.

---

## E-080 — A hand-built 5-vertex algebra with a length-4 commutativity relation `abde = acde` is gate-admitted at `d` while `tiltingPlus` is False and the Cartan congruence fails; the same holds for all 6 padded versions at n = 5..7, and the length-3 square and the monomial control behave otherwise
*2026-10-01* · **For n = 5..7 (chain prefix + square a>b, a>c, b>d, c>d + d>e + chain suffix; 18 algebras), at every vertex with an outgoing arrow: relation `abde = acde` (6 algebras) has exactly one gate-admitted vertex with `tiltingPlus` False, always `d`, and the repo's rewrite fails Cartan(child) = R C R^T there; relation `abd = acd` (6) is (True, True) everywhere; relation `abde = 0, acde = 0` (6) has the gate refuse `d`. `tiltingPlus` and the congruence agree on all admitted steps (0 disagreements; gate-refused with `tiltingPlus` True: 0). Mechanism: `e_a A e_d = <abd, acd>` has dimension 2 and right multiplication by `d>e` sends both to the one element `abde = acde`, so the one map of Aihara-Iyama 2.32(b) / Ladkani 2.3(c) has kernel `abd - acd`; with the relation at length 3 the space has dimension 1 and the map is injective.** *Workshop round 011, scholar, refereed by theorist*

**Limits.** This answers E-068's request for a smaller instance of the step-7 shape: the shape occurs at n = 5, so n = 10 is not special. The algebras are hand-built, not shown reachable from an LNA by guarded steps, so it does not touch H-015's LNA scope, and it is not an extra gate-admitted rejection on a walk (STEERING round 002, question 1, still unmet). "Same shape as E-032 step 7" is not checked as an isomorphism (E-068's relation reads `+ = 0`, the script uses equality). The Cartan failure is only as independent as the repo's rewrite: it shows the rewrite is not End(T) of the one-map approximation, not that the child is not derived equivalent; no Cartan matrices are printed in the note and End(T) was not computed independently. The one-map identity itself (AI = Ladkani = `tiltingPlus`) is not derived. CHZ arXiv:2509.12983 (Cor 3.6 "monomial" wording) is **unread**: arxiv.org is refused by the proxy. *[Round 055, E-171: the paper states no "monomial" hypothesis in Cor 3.6; its Example 3.4 silently needs one; a 5-vertex non-monomial example separates Prop 3.5(2) from Cor 3.6(2).]*

**Reproduction.** `timeout 10m .venv/bin/python workshop/rounds/011/scholar_square.py` (2 s).

---

## E-079 — The key-coarser lists A (even n) and B (odd n) of E-076 are the words whose placements alternate between the two single-relation orbits of `3@2` and `5@0` (even n) or `3@3` and `6@0` (odd n); the census rule gives list A at n = 12, 14, 16, 18 and list B without `5046 5056` at n = 13, 15, 17 (a fit at 12..16 and a consistency check at 17, 18, not a prediction)
*2026-10-01* · **For n = 12..20 the reduced orbits P (of `3@2` / `3@3`) and Q (of `5@0` / `6@0`) are closed, disjoint, each holds its own mirror, with `35` (even n) / `36` (odd n) at even offsets in P and odd offsets in Q (sizes n = 12..20: P 178, 449, 320, 743, 516, 1123, 774, 1597, 1102; Q 148, 224, 272, 390, 446, 614, 678, 904, 976); for n = 14..20 these four rows are the only single-relation rows with that key (n = 12, 13 have a third pair `9@..`). The rule "every placement lies in single-relation orbits, alternating between exactly two orbits that share a key and each hold their own mirror" reproduces list A at n = 12, 14, 16, 18 and list B minus `5046 5056` at n = 13, 15, 17; `406` alternates between two single-relation orbits with one key but is not in B because the mirror swaps them. Observation: the orbit of `4@0` holds `3@1` at every n = 12..16, while `k@0` for k >= 5 joins a 3-orbit only when k and n have the same parity (n <= 16).** *Workshop round 011, theorist, refereed by skeptic*

**Limits.** The rule was tuned on lists A, B at n = 12..16 (the mirror clause was added to remove `406`), so 12..16 is a fit. At n = 17, 18 no key-coarser list was ever computed: the comparison is against the hard-coded n <= 16 lists, so those two n show only that the rule's output is stable, not that the words are key-coarser there. The rule misses 2 of the 10 words of list B (`5046 5056`, placements in orbits holding no single relation) at every odd n. No selectivity null. No move sequence `35@o -> 35@(o+2)` was exhibited; P != Q is a reachability fact of the guarded walk. The letter-4 observation is for n = 12..16 and does not explain why `444` merges (E-077). Null results: no GF(2) functional of the rows, none of nine integer statistics mod 2 or 4, and no Smith normal form of five Coxeter-matrix polynomials separates P from Q. A referee re-ran `predict.py 18`, `census2.py 18`, `triples.py 8 20` with matching output.

**Reproduction.** `timeout 10m .venv/bin/python workshop/rounds/011/theorist_predict.py 18` (6 s); `timeout 10m .venv/bin/python workshop/rounds/011/theorist_census2.py 18` (about 1 min); `.venv/bin/python workshop/rounds/011/theorist_triples.py 8 20`; `.venv/bin/python workshop/rounds/011/theorist_k0.py 12 16`.

---

## E-078 — All 16 K = 4 candidates at n = 9 reach no quipu-class member at depth 6 (the 13 not yet searched, 308-567 s each under a 600 s cap)
*2026-10-01* · **`workshop/rounds/010/toolsmith_verify.py 9 6 4 -1 --cand I` for I in 1, 2, 3, 5, 6, 7, 9, 10, 11, 12, 13, 14, 15 finishes with `reached []` and rc 0 each; with indices 0, 4, 8 (E-074, E-075) all 16 candidates are negative at depth 6. Wall seconds with four shards at once: 308, 359, 524, 453, 488, 314, 524, 518, 567, 474, 322, 365, 309 (cand 11 only 33 s under the cap). A referee re-ran index 15 alone: `reached []`, 308 s, the same as in the shard, and checked all 16 indices against `--list`.** *Workshop round 011, experimentalist, refereed by toolsmith*

**Limits.** A bounded negative: by E-071 the search finds a class only if a member lies within its depth, and no depth-6 control exists at n = 9 (E-074's L = 5 control at n = 6, 7 is the nearest). The completion test is rc 0 plus a `reached` line (a timeout leaves neither). The output has no node count, so an early exit cannot be told from a full search. Only the 16 candidates of K = 4 were searched, not the 160 of K = 100. Depth 7 is about 5.5 times depth 6 (two data pairs), so it does not fit a 10-minute shard (Menu 4); `--budget-hours` is checked only between candidates.

**Reproduction.** `workshop/rounds/011/experimentalist_shards.sh I` (300-570 s each; it runs the `toolsmith_verify.py` command above under `timeout 10m`); outputs `workshop/rounds/011/experimentalist_cand{I}.txt`, times `experimentalist_shard_times.txt`.

---

## E-077 — A scan of every nondecreasing 3-letter word at n = 12..15 finds `444` the only merged `aaa` (a = 3..9), but words containing a 4 are over-represented among merged words (55/100 against 3/121 with neither 4 nor 2), so "a = 4 special" does not single out the collapse to `34`
*2026-10-01* · **Over 291 word-cells (letters 1..9, at least 4 interior offsets), "merged" = the reduced-walk orbit of the word at one interior offset holds it at every offset. Among `aaa`, a = 3..9, only `444` merges at n = 12..15 (333, 555, 666, 777, 888, 999 rigid in all 22 cells; a referee's probe at n = 16 agrees for 333, 444, 555; `222` is a size-1 orbit, so a = 2 is untestable). Pooled merged rates: all 84/291; contains a 4 55/100; no 4 29/191; no 4 and no 2 3/121 (`568` at 14, 15, `679` at 15); no 4 with a 2 26/70. Words with a 4 and no `34` merge (`445 446 447 448 456 457 467 468 478`) while `344 345 347 348 349` do not (`346` does).** *Workshop round 010, skeptic, refereed by experimentalist*

**Limits.** *[Round 015, E-088: "20 of 25" is not reproducible; the scan gives 11 of 25.]* The cells are heavily dependent: at n = 14 the orbit 3767 holds 20 of the 25 merged words, so the 0.55 rate measures largely one big orbit and no p-value is given; the referee asked for the count of merged words in the `444` orbit against other orbits, which was not made. The all-offsets test is easier for short (large-letter) words. The result supports "words with a 4 are over-represented in the large orbit", not "merging is a property of the letter 4". `34x` lies outside E-073's stated criterion, so its rigidity does not by itself refute the `34` route; the data cannot tell the `444 -> 34` mechanism from any other. One offset per word; n = 12..15 only; words with zeros and 4-letter words not scanned.

**Reproduction.** From the repository root: `timeout 10m .venv/bin/python workshop/rounds/010/skeptic_scan.py 14 4` (about 1 min; n = 12, 13, 15 likewise); `.venv/bin/python workshop/rounds/010/skeptic_stats.py` (output `skeptic_stats_out.txt`); `timeout 10m .venv/bin/python workshop/rounds/010/skeptic_probe.py 14 44 333 444 555`.

---

## E-076 — The key-coarser cores of the `--max-word 4` catalogue are the same 9 words at n = 12, 14, 16 and the same 10 at n = 13, 15, and the size-20300 orbits of `348`, `349` at n = 16 are the `4056` orbit and its mirror (n <= 16, word length <= 4)
*2026-10-01* · **At n = 14, 15, 16 all 139 cores close (limit 1500000); orbit-plus-mirror equals the key in 130, 129, 130, the key is coarser in 9, 10, 9 and finer or incomparable in none. List A (n = 12, 14, 16): `35 455 3334 3336 5003 5055 5504 5505 5506`; list B (n = 13, 15): `36 405 466 3335 5004 5006 5046 5056 5066 5605`; in each the orbits are the two parity classes and the key merges them. At n = 16 the walks of `4056`@1, `348`@2, `349`@3 have identical row sets (20300 rows), likewise `4056`@2, `348`@3, `349`@1; the two sets are disjoint and each holds the mirror of the other's start row.** *Workshop round 010, experimentalist, refereed by skeptic*

**Limits.** The equality of the lists is of word lists over three even and two odd n (n = 10 not rerun here; E-066 has its counts); nothing for n >= 17 or `--max-word 5`. `46 3355 3445` at n = 16 not rechecked against the 20300 orbit (E-066 identified them with `4056`). Why these words are the parity classes is unexplained. Each n ran in resumed windows of at most 9 minutes (n = 16 about 60 minutes in all).

**Reproduction.** `timeout 10m .venv/bin/python workshop/rounds/006/toolsmith_orbitclass.py N --jobs 4` for N = 14, 15, 16, repeating until it prints `n = N: 139 cores` (the ledger resumes; never two windows of one n at once); `timeout 10m .venv/bin/python workshop/rounds/010/experimentalist_same20300.py` (2 to 6 min); outputs `experimentalist_keycoarser_out.txt`, `experimentalist_same20300_out.txt`.

---

## E-075 — `toolsmith_verify.py` shards the n = 9 H-017 search by candidate and budget; the E-074 depth-5 negative reproduces and a second K = 1 candidate at depth 6 reaches nothing in 434 s (one candidate fits a 10-minute shard)
*2026-10-01* · **`workshop/rounds/010/toolsmith_verify.py` is `rounds/004/maverick_verify.py` plus `--list`, `--cand I[,J..]` and `--budget-hours H` (exit 2 before the next candidate once H hours are spent; checked between candidates only, so it does not interrupt a running one); search code unchanged (a referee diffed it). Candidate numbering depends on K: K = 1 gives 4 candidates, K = 4 gives 16, K = 100 gives 160, and the K = 1 candidates 0..3 are K = 4 indices 0, 4, 8, 12. At n = 9, K = 1: depth 5 reaches [] for all four (261 s; 42/66/79/68 s); K = 1 candidate 2 at depth 6 reaches [] in 434 s (referee 440 s), 5.5 times its depth-5 time. With E-074's candidate 1 (280 s) that is two depth 5 to 6 pairs, 5.4 to 5.7.** *Workshop round 010, toolsmith, refereed by theorist*

**Limits.** A reproduction of E-074 with tooling; the new data are one depth-6 negative with saved output. K = 4 index 8 is already done at depth 6 (so is index 4 by E-074's candidate 1): a 16-shard plan should skip them. 12 of the 16 candidates remain untimed at depth 6, so a candidate over the 10-minute cap is possible. The `--budget-hours 0.002` test (candidate 0 runs, rc 2) depends on machine speed; `--budget-hours 0` expecting all skipped does not. Under `--cand` the budget message lists only the selected candidates not searched.

**Reproduction.** `timeout 10m .venv/bin/python workshop/rounds/010/toolsmith_verify.py 9 5 4 -1 --list`; `... 9 5 1 -1 --budget-hours 1` (261 s); `... 9 6 1 -1 --cand 2` (440 s); outputs `toolsmith_verify_n9_d5.txt`, `toolsmith_verify_n9_d6_cand2.txt`.

---

## E-074 — The H-017 search passes an L = 5 control (42 of 42 at n = 6, 8 of 8 near-trivial LNAs at n = 7, 0 of 50 at depth L - 1); at n = 9 the four K = 1 below-diagonal candidates reach nothing at depth 5, and depth 6 costs about 5.7 times depth 5
*2026-09-30* · **`maverick_control5.py` rebuilds the longest-relation-set member of each LNA reached by a depth-5 walk (path length L = 5) as a path algebra and searches from it with the Coxeter guard on: n = 6, every LNA (42): source returned 42/42 at depth 5, 0/42 at depth 4; n = 7, the first 8 LNAs by sort order: 8/8 and 0/8. That fills E-071's missing L >= 5 case for n = 6. At n = 9 (`maverick_verify.py 9 D 1 -1`, the 4 measured K = 1 candidates): nothing reached at depth 4 (9-17 s each), nothing at depth 5 (49-98 s each, 321 s in all), nothing at depth 6 for candidate 1 (280 s). Depth 6 for the four is about 30 min, for all 16 candidates about 2 h (one candidate per 10-minute shard); depth 7 about 27 min per candidate** → H-017, E-071, E-065 · *workshop round 009, maverick, refereed by toolsmith*

**Limits.** The depth-5 negative excludes only members within 5 steps; the forward walks of E-065 needed depth 6 for `3033030` and `4444400`. The "recorded paths are shortest" check (50/50) runs the same exhaustive DFS and is a consistency check only. The n = 7 sample is 8 of 132 LNAs, all near-trivial; the n = 9 depth 5 and 6 outputs were not saved; the other 12 of the 16 candidates were not sized; the growth factor 5.7 rests on one depth 5-to-6 pair. A class with no hereditary member is still uncontrolled.

**Reproduction.** `timeout 10m .venv/bin/python workshop/rounds/009/maverick_control5.py 6 5 5 1` (42/42, about 3 min); `... 7 5 5 1 8` (8/8, 111 s); `timeout 10m .venv/bin/python workshop/rounds/004/maverick_verify.py 9 5 1 -1` (321 s); outputs `maverick_control5_n6.txt`, `maverick_control5_n7.txt`.

---

## E-073 — The drift families `aax` close into chain pairs with `k = 2x + 3 - a` for a = 3, 5, 6 (and 7 at n = 15) but `44x` joins the big orbit, matching a computed criterion: the seed `aaa` collapses to `34` only for a = 4
*2026-09-30* · **For `aax` the double mutation drifts `aax@o -> aa(x-1)@(o+1)` and the chain ends at the seed `aaa`; the family closes into pairs `{c, n-c}` unless the seed's span-2 collapse reaches the sliding word `44`. The collapse of `aaa` is `(a-1)a`: `23`, `45`, `56` do not reach a slider and the families are rigid, `34` does (7-step path `34@5 <- 403@6 ... 44@5` at n = 14) and `444@o` is in the orbit of `333@0` at every offset. n = 14 (`55x` x = 5..8, `66x` x = 6..8, predictions printed before the run): all rigid, `s = 6, 4, 2, 0` for `55x`, `5, 3, 1` for `66x`, all orbits closed; `33x` rechecked; `44x` one orbit of size 3767. Referee's extra runs: `55x` n = 12, 13; `66x` n = 13; `44x` n = 12 (merged, 1410); `77x` n = 15 (rigid, pairs `[0,5],[1,4],[2,3]`). The broader criterion "the orbit holds a span <= 3 word at every offset" fails (10 of 24 cells agree)** → H-021, E-067 · *workshop round 009, theorist, refereed by experimentalist*

**Limits.** A computed criterion with one positive datum (a = 4): not proved. Why `34` alone reaches the slider (`3333 <-> 3403` has no analogue for `23`, `45`, `56`) is unexplained. The drift for x > a is evidenced by the pair structure only, not displayed. a = 2, 8, 9 and n >= 16 not run; `34x`, `45x` are outside the criterion (no drift for `45x`).

**Reproduction.** `.venv/bin/python workshop/rounds/009/theorist_nbrs.py 44 4-6`; `.venv/bin/python workshop/rounds/009/theorist_path34.py`; `timeout 10m .venv/bin/python workshop/rounds/009/theorist_closure.py 14 55 5-8` (about 4 min; outputs `theorist_closure_*_n14.txt`); `timeout 10m .venv/bin/python workshop/rounds/009/theorist_translator.py 14 33 4-8` (the failed broader criterion).

---

## E-072 — The equal-size singleton pairs of `344`, `348`, `349` at n = 15..17 and `4046` at n = 14..16 are each one orbit and its mirror, and orbit-plus-mirror equals the key in all 12 cells; the key-coarser cores of E-066 at n = 12, 13 are disjoint from the 7 cores of E-061
*2026-09-30* · **All 12 orbit walks closed (limit 400000). Every unmerged pair of equal size is joined by the mirror (e.g. `348@16` `{2,3}` of size 20300, `349@17` `{1,4}`, `4046@16` `{1,4}{2,3}`), so the E-070 size-paired singletons are one orbit plus its mirror. The key-coarser cores are 9 at n = 12 (`35 455 3334 3336 5003 5055 5504 5505 5506`) and 10 at n = 13 (`36 405 466 3335 5004 5006 5046 5056 5066 5605`); neither meets the 7 of E-061 (`344 366 4044 4403 4404 4405 4605`). The key-coarser cores are parity-class orbits that each hold their own mirror; the 7 pair at n = 12 and mirror-join at n = 13, but the joins also occur at even n (`348@16`, `349@16`, `4046@14`, `4046@16`), so "pair at even n, mirror-join at odd n" is not supported** → H-021, E-066, E-070 · *workshop round 009, experimentalist, refereed by skeptic*

**Limits.** Only `n = 17` lies outside E-066's range; the n = 14..16 joins duplicate E-066 rows. The key-coarser lists were printed for n = 12, 13 only. Whether size 20300 of `348`, `349` at n = 16 is the orbit of `4056` (E-066) was not tested. Nothing for n >= 18 or x >= 10.

**Reproduction.** `timeout 10m .venv/bin/python workshop/rounds/009/experimentalist_mirrorjoin.py 17 344 348 349 --limit 400000` (about 7 min; n = 16 about 6 min; `4046` at 16 about 3 min; output `experimentalist_mirrorjoin_out.txt`); `.venv/bin/python workshop/rounds/006/toolsmith_orbitclass.py 12 --jobs 4`, same at 13.

---

## E-071 — The H-017 mutation search returns the source LNA in 273 of 273 round trips at n = 7 (91 of 132 LNAs) and 84 of 84 at n = 6 from depth L, and in 0 of 84 (n = 6) and 0 of 132 (n = 7) at depth L - 1; so a depth-4 negative means "no member within 4 steps" and no more
*2026-09-30* · **Positive control for the round-004 search (`search.linesReachedFrom` via `families.verify`, Coxeter guard on): quipu-with-relations members found by a depth-4 walk (the 3 longest-path members per LNA, path length L = 4 at n = 7, 3 at n = 6) are rebuilt as path algebras and searched at depth L: the source LNA is returned every time. At depth L - 1 it is returned never. Consequence: round 004's depth-4 "reached nothing" for 16 below-diagonal candidates at n = 9 excludes only class members within 4 steps; the forward walks needed depth 6 for `3033030` and `4444400`** → H-017, E-065 · *workshop round 007, maverick, refereed by experimentalist*

**Limits.** The round trip tests inverse-move handling, not independent discovery. The negative control relies on L being a shortest path (not checked). n = 7 covers 91 of 132 LNAs (10-minute cap; the tail is untested); no L >= 5 case; at n <= 8 every LNA lies in a quipu class, so a class with no hereditary member (n = 9) is not controlled. Referee's extra run: `SHORT=1 maverick_control.py 7 4 4 1`, 0/132.

**Reproduction.** `timeout 10m .venv/bin/python workshop/rounds/007/maverick_control.py 6 3 3 2` (84/84, 28 s); `... 7 4 4 3` (cap; output `maverick_control_n7.txt`); `SHORT=1 timeout 10m .venv/bin/python workshop/rounds/007/maverick_control.py 6 4 4 2` (0/84).

---

## E-070 — For `34x` at n = 14..17 (x = 4, 5, 7, 8, 9) the offset orbits pair as `o <-> hi - o`, i.e. `k = x + 3` and not `2x`; `346` is one orbit; `45x` has no reflection; `4046` is a size-paired reflection (`k = 11`), the parity translation belongs to `5046`/`5056` at odd n
*2026-09-30* · **20 of 20 cells (x = 4, 5, 7, 8, 9; n = 14..17) close their orbits with pair sum `s = hi = n - x - 3`; `k = x + 3` is this restated (n-independence adds nothing beyond 0 and hi sharing an orbit). The middle singletons are paired by equal orbit size only, not shown to be mirror images. `346` is one orbit at all n (the `333@0` orbit of E-067 not rechecked). `456`, `457` one orbit; `455`, `458`, `459` split by offset parity at some n only. `4046` at n = 12..16: `s = n - 11`, one lone large orbit at `hi`, size-paired; `5046` splits by parity at n = 13, 15. The E-062 statement that `4046` gives `{0,2},{1,3}` at n = 13 did not reproduce: `{0,2},{1},{3}`** → H-021, H-020, E-062, E-063, E-067 · *workshop round 007, experimentalist, refereed by skeptic*

**Limits.** x >= 10 and n >= 18 not run; `44x` not run; low-power cells `349@14`, `348@14`, `349@15` (one or two pairs); the mirror-join check of E-066 was not run on the singleton pairs.

**Reproduction.** `timeout 10m .venv/bin/python workshop/rounds/007/experimentalist_kd.py 14 34 3-9` (55 s; n = 16 about 8 min, n = 17 per x), `.venv/bin/python workshop/rounds/007/experimentalist_table.py`, `timeout 10m .venv/bin/python workshop/rounds/007/experimentalist_core4046.py 13 4046`.

---

## E-069 — Null test for the `|R| <= 4` reflection fits at n = 13: 39 of 109 fits are vacuous (one orbit) and of the 70 informative ones a shuffled partition fits with mean probability 0.73; the interior-core centre formula `s = first + last outside offset` (13/13) survives, the n = 15, 16 fits of the 12 E-062 cores survive
*2026-09-30* · **Null: keep each core's offsets and orbit block sizes, reassign offsets to blocks uniformly, run `fit()` (`d <= 6`). n = 13: 7 of 70 informative fits have P(null reaches `d <= d_obs`) < 0.05 (32 of 70 < 0.20). n = 15: 10 of 12, n = 16: 9 of 9 E-062 cores < 0.05. Interior cores: chance expects 4.1 of 13 centre hits, observed 13; naive product of the P values 1e-7, effective about 1e-3 to 1e-4 after collapsing the correlated families. E-063's "allI 45/62, allO 10/13" are padded by the 39 one-orbit cores (informative: 9/26 and 7/10; the allO 7/10 is a statement against null A, about 2.3 expected)** → H-021, E-062, E-063 · *workshop round 007, skeptic, refereed by theorist*

**Limits.** The uniform-label null ignores that neighbouring offsets tend to share orbits; no neighbour-aware or contiguous null is committed. The interior class and the 12 n = 15/16 cores were chosen after fitting at 13. Nothing about `k(c)` itself was tested.

**Reproduction.** `.venv/bin/python workshop/rounds/007/skeptic_null.py 300` (output `skeptic_null_out.txt`, seconds), `.venv/bin/python workshop/rounds/007/skeptic_null2.py 1000` (centre formula, n = 13; output `skeptic_null2_n13.txt`).

---

## E-066 — Over the 139 placed cores of the `--max-word 4` catalogue at n = 10, 12..16, orbit-plus-mirror classes refine the Coxeter-key classes in every core; the 20300 pairs of `4056`, `46`, `3355`, `3445` at n = 16 are one orbit and its mirror
*2026-09-30* · **For each n in 10, 12, 13, 14, 15, 16, all orbits of the 139 placed cores (484 words, 345 without a placement) close (limit 1500000). The partition of offsets by orbit-plus-mirror (orbits joined when one holds the mirror of an offset of the other) refines the key partition in every core: key finer than orbit+mirror in 0 cores, incomparable in 0, equal in 132 (n = 10), 130 (n = 12, 14, 16), 129 (n = 13, 15). The exceptions are key-coarser cores (7 at n = 10, 9 at even n >= 12, 10 at odd n), where the orbits are the two parity classes `{0,2,..}{1,3,..}`, each holding its own mirror, and the key is one class. At n = 16 the eight orbits of size 20300 (`4056` offsets 1, 2; `46` 3, 4; `3355` 4, 5; `3445` 2, 3) are two orbits X and its mirror X*: X holds `4056`@1, `46`@3, `3355`@5, `3445`@2; 28 pairs have equal or disjoint row sets (12 share all rows, 16 none). So E-064's unmerged middle pair and E-060's `{1,2}` of `4056` are one phenomenon, and "key pairs them, orbits do not" is resolved by the mirror join, not by an error of the key** → H-021, E-052, E-060, E-064, F-053 · *workshop round 006, toolsmith, refereed by skeptic*

**Limits.** Cores of at most 4 letters, n <= 16, closed orbits only. Key equality is not proved to imply orbit+mirror equality; different keys implied different classes in all 139 x 6 cases, so it is a prefilter candidate, not one to skip walks with. The key-coarser sets are not compared with the 7 cores of E-061. The ledger's `mirrors` is the loose reading (an orbit holding the mirror of any offset); that is exactly the orbit of the mirror, so the join is sound (referee). Referee reproduced the counts from the ledgers and the `--same-orbit` run (12 shared, 16 disjoint pairs).

**Reproduction.** `timeout 10m .venv/bin/python workshop/rounds/006/toolsmith_orbitclass.py 14` (598 s); n = 15 (2 slices), 16 (4 slices): rerun until exit 0 (ledger resumes); `... --same-orbit` (about 6 min). n = 12 takes 48 s.

---

## E-067 — `k(33x) = 2x` and `d = x - 3` follow from a drift of the double mutation (`33x@o -> 33(x-1)@(o+1)`, label `c = x + o` conserved) and the self-dual seed `333`; the lower bound is derived, the upper bound only computed, and the argument fails for `44x`
*2026-09-30* · **(1) For x >= 5 the floating rule table does nothing to `33x` in the interior (orbit of size 1); for x = 4 only `334 <-> 333`. The interior moves come from the double mutation (F-032). (2) The double mutation on the middle relation sends `33x@o` to `33(x-1)@(o+1)` (and its dual the reverse), so `c = x + o` is constant along a chain `S_c = {33y@(c-y)}`; checked against `doubleMutation.rewritesOf` for all 33 placements at n = 14. `333` is self-dual and joins the chain `S_c` to the mirror of `S_{n-c}`, so `33x@o` and `33x@o'` share an orbit iff `{o + x, o' + x} = {c, n-c}`, i.e. `o' = o` or `o' = n - 2x - o`: `s = n - 2x`, `k = 2x`; offsets `o > s` have no partner and there are `x - 3` of them. (3) Test: for every `33x@o`, x = 3..8, at n = 14, 15, 16 (135 placements, all orbits closed), the `33y@p` rows in the orbit are exactly those with `y + p in {x + o, n - x - o}`: 135/135. Referee added n = 17, x = 7, o = 0..2: closed, matches (sizes 1363, 1449, 1449). (4) Extensions: `44x` has the same drift and self-dual seed `444`, so the argument would predict `k = 2x - 1`, `d = x - 4`, but every `44x`, x = 4..8 at n = 14..16 lies in one orbit with `333@0`: **the argument does not extend**. `345` is explained (`334@o -> 4444@o <- 345@o`), `34x` for other x is observed only (`k = x + 3`, x = 5 at n = 14..16; x = 7, 8 have no power), `45x` has no drift move** → H-021, H-020, F-032, F-051, E-063 · *workshop round 006, theorist, refereed by experimentalist*

**Limits.** The end link (the mirror chain joined back to the 33 rows by anchored/edge moves) and the upper bound "nothing else is in the orbit" are not derived. The test compares only the `33y` rows held in the orbit, not the whole orbit; "conserved label along a drift chain" is what is shown, not a conservation law of the orbit, which leaves the family. n = 14..16, x <= 8 (x = 9 excluded by a script cap), plus the referee's n = 17, x = 7. The 34x/44x/45x link runs at n = 16 were partly unfinished. Forward orbits of the reduced walk, not derived equivalence.

**Reproduction.** `.venv/bin/python workshop/rounds/006/theorist_chain.py 14` (53 s; also 15, 16); `theorist_rule.py` (1 s); outputs `workshop/rounds/006/theorist_chain_n{14,15,16}.txt`; extensions `theorist_link.py`, outputs `theorist_link_{34,44,45}x_n{15,16}.txt`.

---

## E-068 — The rejection at E-032 step 7 is located: the parent has a commutativity element `c = [8,6,4] + [8,10,4]` of `e_8 A e_4` with `c * (4->9) = 0`, where the map `p |-> (p beta)_beta` of Aihara-Iyama 2.32(b) / Ladkani 2.3(c) loses injectivity
*2026-09-30* · **Replaying `[4,6,4,6,9,4,4,6]` from the relation dual of `03033030`: the step-7 parent has 10 vertices, arrows 1>2>3>5>7>8, 8>6, 8>10, 6>4, 10>4, 4>9, the commutativity relation `8,6,4,9 + 8,10,4,9 = 0`, and the only arrow out of 4 is 4>9. The map on `e_i A e_4` has full rank for every i != 4 except i = 8 (dim 2, rank 1). Every step has gate = True; the side test is right=True / left=False at steps 1, 3, 6 and right=False at step 7. The rejection is not new (E-057, E-032, F-038); new is the explicit kernel element and its location** → H-015, H-010, E-032, E-057, E-059 · *workshop round 006, scholar, refereed by skeptic*

**Limits.** AI 2.32(b), Ladkani 2.3(c) and `tiltingPlus` being one map is stated by the author without a derivation (appears to be, not shown), so agreement is not independent corroboration of the code. "n = 10 is the first size with a commutative square into a vertex with one outgoing arrow" is untested (only n <= 7 was covered by E-059; a smaller instance at n = 5..7 was not built). The remark that CHZ Cor 3.6 in its path-wise wording would pass step 7 on this non-monomial parent rests on the repo's summary only (arXiv blocked), so **UNVERIFIED**; a flag is added to `literature/2509.12983`. *[Round 055, E-171: no longer UNVERIFIED; see E-171.]*

**Reproduction.** `timeout 10m .venv/bin/python workshop/rounds/006/scholar_step7.py` and `.../scholar_sides.py` (seconds each).

---

## E-065 — H-017 survives to depth 6 at n = 9, but the Coxeter polynomial cannot see (cords, relations); the Euler-form signature separates "outside every quipu class" for n = 8..11
*2026-09-30* · **n = 9: the quipus proved in the classes of the nine LNAs outside a quipu class have (cords, relations) exactly the ten recorded pairs at depth 4 and 5 (all nine LNAs) and depth 6 (`3033030`, `4444400`); none has relations <= cords. Per-LNA minima depend on depth (`4444400`: 2 at depth 5, 1 at depth 6). Coxeter trace is -1 for every tree algebra with monomial relations, and `c_{n-2}` is not a function of (cords, relations). Signature of `C + C^T`: for every LNA of length 8..11, `pos <= n-2` iff the LNA lies in no quipu class (n = 8: none outside; 9: 9; 10: 262; 11: 2647). Quipu => `pos >= n-1` holds by computation for n <= 12; the converse at n = 12 is unrun; at n = 13 the proof method breaks (`P^(1,0,3,0,1)_(1,1,1,1)`, one bad quipu of 241), but no LNA in that class is exhibited, so the criterion is not shown false there** → H-017, F-034, F-045, F-048 · *workshop round 004, maverick, refereed by skeptic*

**What it says and does not say.** Speculation level: tested on small cases. H-017 is not refuted and not proved. One relation (gldim <= 2) is a rank-2 perturbation of the form and lowers `pos` by at most 1, so a quipu in such a class needs at least 1 or 2 relations, independent of cords; it cannot give "relations > cords". The trace statement for hereditary trees is Happel's `a_1 = 1` (`literature/2509.02375-coxeter-coefficients-trees.md`, Theorem 1.1); its extension to monomial relations (arrows contribute `n-1`, a zero relation contributes 0 to `sum C_ij (C^-1)_ij`) is the round's own; the referee checked it on 3000 random monomial trees, n = 3..11, 0 failures. The signature criterion at n = 9 restates F-045's corank-2 set; new at 10 and 11 and small. **Not evidence:** the search from 16 below-diagonal polynomial-match candidates to depth 4 reached no LNA, with no positive control, so it neither supports nor refutes the sharp prediction. Not reproduced by the referee: n = 12 (over 10 min), n = 11, n = 14, 15 counts, and the depth 5/6 walks.

**Reproduction.** `.venv/bin/python workshop/rounds/004/maverick_corank.py 9` (also 8, 10, 11 about 4 min); `maverick_quipu_pos.py 13` (47 s); `maverick_coeff.py 6`; `maverick_reached.py 9 4` (107 s), `maverick_reached.py 9 6 3033030` (under 10 min); `maverick_census.py 9`, `maverick_euler.py 9`, `maverick_profile.py 9`, `maverick_verify.py 9 4 4 -1`. Referee reproduced the signature tables n <= 10, the n = 13 bad quipu, and `c_{n-1} = 1`.

---

## E-064 — For the 12 cores of E-062, the centre `s = n - k` and `d` are unchanged at n = 15 and 16; at 16 three cores (`46 3355 3445`) lose the fit through an unmerged middle pair of equal size
*2026-09-30* · **n = 15: 12 of 12 fit, every core has the `k` and `d` of n = 13 and 14, all orbits closed. n = 16: 9 of 12 fit with the same `k`, `d`; `46 3355 3445` have no fit under the round-002 rule (`|d| <= 6`, merged middle pair required): every orbit is closed under the centre `16 - k` except the two middle offsets, which are two singleton orbits of the same size 20300 (`46 {3}{4}`, `3355 {4}{5}`, `3445 {2}{3}`). So the 12 pair at 13, 14, 15 and mostly at 16: the parity split of E-061 does not carry over to them. Slide rule `s` = first + last outside offset at 15: 8 of 12 (fails `4045 4506 4556`, and `334` all inside); interior blocks 5 of 5 (`504`, m = 6, one case with m >= 6)** → H-021, E-060, E-061, E-062, F-053 · *workshop round 004, experimentalist, refereed by scholar*

**Limits.** "No fit" means the middle pair is unmerged under the round-002 rule; the equal sizes are the only sign of the reflection, so this is not a loss of the symmetry as such. The same size 20300 and the same kind of unmerged middle pair are recorded at n = 16 for `4056` in E-060, so the phenomenon is not new; new is that it hits 3 of the 12 pairing cores at 16 with the centre still `n - k`. Whether 20300 is one shared orbit across these cores was not checked. n = 17, 18 unrun; the other 127 cores unrun at 15 and 16; no mechanism. Referee re-ran `46` at 16 (178 s) and the shift table: identical.

**Reproduction.** `.venv/bin/python workshop/rounds/004/experimentalist_shift.py workshop/rounds/004/experimentalist_census_12cores_n15.jsonl workshop/rounds/004/experimentalist_census_12cores_n16.jsonl` (seconds); the censuses: `workshop/rounds/002/experimentalist_census.py 15 --cores <core>` (about 3 min per core), 16 (160 s alone); run at most 4 at once.

---

## E-063 — The interior / end-touch split is a committed column and explains none of the 7 failures; for the family `33x`, `k = 2x` and `d = x - 3` at n = 13..17, x = 3..7
*2026-09-30* · **`theorist_shortfall.py` now prints the class (allI, allO, int, end0, endhi, endboth), the prediction `s` = first + last outside offset and every slide-consistent centre. n = 13, 109 cores with a fit: int 13/13, end0 7/10, endhi 10/11, allO 10/13, allI 45/62 (E-062's 13/13 and 17/21). The fitted centre is slide-consistent in 109/109 cores, so the slide rules centres out and never selects one. End-touching failures: the orbits take the smaller consistent centre for `4045 3556 4556` and the larger for `4506`, so there is no min/max rule. All-outside failures `4046 5046 5056`: the slide is silent; orbits `{0,2},{1,3}` look like a translation of period 2, not a reflection (unverified, no null). `33x`: `k = 2x`, `hi = n - x - 3`, `d = x - 3`, the `d` top offsets singleton orbits; 20 fits at n = 13..17 for x = 3..6, no deviation; chair added `337` at n = 15, 16, 17 after the referee's request: `k = 14`, `d = 4` at all three (at 15 the fit is one pair, low power)** → H-021, H-020, E-062, F-053 · *workshop round 004, theorist, refereed by skeptic*

**Limits.** `k = 2x` is a line through five families (x = 3..7), each checked at several n, not a law; it is a description, and the mechanism is not found. At n = 13, `|R| <= 4` fits (one adjacent pair) have almost no power, which weakens both the pass counts and the reading of the 3 all-outside cores. The fitted centre is unique for 59 of the 109 cores (the rest have several closing centres, so `d` is not a fit artefact only for those 59); slides are n = 13 only. Referee re-ran all three scripts: byte-identical output.

**Reproduction.** `.venv/bin/python workshop/rounds/004/theorist_shortfall.py`, `theorist_k.py`, `theorist_33x.py` (seconds, from the committed data); the `33x` censuses: `workshop/rounds/002/experimentalist_census.py $n --cores 33,333,334,335,336 --out ...` for n = 14..17 (about 2 min in parallel); `337`: same script with `--cores 337` for n = 15, 16, 17 (`workshop/rounds/004/chair_337_n{15,16,17}.jsonl`, about 5 min).

---

## E-062 — For 13 of 13 cores whose outside block is interior, the reflection centre is the first plus the last outside offset (`d = t - h`), at n = 13; 3 of 3 at n = 14
*2026-09-30* · **Slides computed for the 395 orbit walks of E-058 (n = 13, 139 cores; no undecided, no orbit with mixed verdicts). Cores with a reflection fit and a mixed slide whose outside block touches neither end: 13, all 13 have fitted `s` = first outside offset + last outside offset, i.e. overhang `d = hi - s = t - h` (tail minus head, H-020). Mixed slide with the block touching an end: 17 of 21 fit (fails `4045 3556 4506 4556`). All outside: 10 of 13 (fails `4046 5046 5056`). All inside (62 cores): the slide is silent about `d`, not tested. n = 14, 12 chosen cores: interior 3/3 (`45 46 504`), end-touching 4/7, as at 13** → H-021, H-020, F-053, E-052, E-058 · *workshop round 003, theorist, refereed by skeptic*

**The result and its limits.** If a centre `s` pairs offsets and the reflection maps the outside block onto itself, then `s` = first outside + last outside and `d = t - h`; that step is a short argument from "the verdict is constant on an orbit" (E-052) and is close to a tautology. The content is that the fold happens in 13 of 13 interior cases. Failures occur only among end-touching blocks (4 of 21 fail), where several centres are slide-consistent and the orbits choose one differing by 1; this is one direction only. F-053 already states the case of `45` (`d = 1`, n = 12..17). Interior blocks at n = 13 have `m` = 2 to 4 outside offsets (5 only for `45` at 14); no interior-block core other than `45` has been tested with `m >= 5`. The n-independence of `s = n - k(c)` and `d` (the restated H-021') rests on 12 cores over one step, 13 -> 14 (all 12 fit again, `s` up by 1, `d` unchanged); the 14 sample is chosen, not a census. The restatement covers only cores that pair; 30 of 139 at n = 13 have no fit and are outside it. Not explained: why the outside block folds onto itself; the formula for `k(c)`.

**Referee's required change not done:** the interior / end-touching split is a described snippet, not a committed column; `theorist_shortfall.py` prints the slide string but not that flag. The counts above were recomputed independently by the referee and agree.

**Reproduction.** `.venv/bin/python workshop/rounds/003/theorist_shortfall.py` (seconds, from `theorist_slides_n13.jsonl`); `.venv/bin/python workshop/rounds/003/theorist_rule.py workshop/rounds/003/theorist_census_n14_sample.jsonl workshop/rounds/003/theorist_slides_n14_sample.jsonl`. The slides: `theorist_slides.py` in 4 shards (about 5 min each).

---

## E-061 — The 7 cores `344 366 4044 4403 4404 4405 4605` pair by a reflection at every even n from 12 to 18 and at none of n = 13, 15, 17 (strict mirror instead)
*2026-09-30* · **For these 7 cores only: n = 12, 14, 16, 18: 7 of 7 pair (fit `d` = 0 for `344 366 4403 4605`, 1 for `4044 4404`, 2 for `4405`, the same at every even n) and hold no strict mirror; n = 13, 15, 17: 7 of 7 have no fit and hold a strict mirror. n = 8..11: mixed, few offsets, weak. All 289 orbit walks closed** → H-021, E-058, F-053 · *workshop round 003, experimentalist, refereed by theorist*

**The run.** E-058 left the 7 as "mirror without reflection" at n = 13. Census (`experimentalist_census.py`, 3 s per core per n) and the round-002 fit, on the 7 cores for n = 8..18 (the n = 13 rows are E-058's). At n = 14, `344` has orbits `{0,7} {1,6} {2,5} {3,4}` (four clean pairs); at n = 13 and 15 the offsets that would fold split into singleton orbits of equal size (n = 13: 50 and 50; n = 15: 64 and 64). That equality is an observation; that the singletons "would pair" is interpretation, and no mechanism is offered. So the 7 are not a family that never pairs; the n = 13 defect is an odd-n effect **for these 7, chosen because they show it at 13**. Nothing is known for the other 132 cores at any n other than 13 (the n = 14 census is parked for the overnight); "no fit" is a statement about the fit rule (`d <= 6`), not the walks. The 8 strict-mirror-true cores of E-058 are these 7 plus `406`, which pairs; the "eight cores pair at n = 13 and 14" of E-052 is a different eight.

**Reproduction.** `.venv/bin/python workshop/rounds/003/experimentalist_table.py workshop/rounds/003/experimentalist_census_7cores_n8_18.jsonl` (seconds; per-core `d` and `s`: `.venv/bin/python workshop/rounds/002/experimentalist_fit.py` on the same file); one core: `.venv/bin/python workshop/rounds/002/experimentalist_census.py 14 --cores 344`. Reproduced by the referee for `344` and `4405` at n = 14, 15, 16.

---

## E-058 — H-021's mirror clause is no "exactly when" on any of three readings, at n = 13 over all 139 cores
*2026-09-30* · **Loose: P => mirror (109/109), mirror => P fails for 20. Strict (mirror of `c@p` in an orbit not holding `p`): true for 8 cores, false for 108 of the 109 pairing cores (by construction: the mirror acts inside the orbit); strict => P fails for 7 (`344 366 4044 4403 4404 4405 4605`). strict2: P => strict2 holds, strict2 => P fails for the same 7** → H-021, F-053, E-055 · *workshop round 002, experimentalist, refereed by skeptic*

**The run.** Round 001's census re-walked (395 orbit walks, all closed, none capped) and the fit
rerun on it: P = "orbits pair by a reflection `o <-> s - o`, overhang `d <= 6`" (109 cores,
`d` histogram 62/28/17/2, 30 no fit). Rows (P, loose, strict, strict2): 108 (y,y,n,y), 1 `406` (y,y,y,y),
10 `30xy 330x` (n,n,n,n), 13 (n,y,n,n) `3033 3034 3044 3303 3346 3456 3466 3566 3606 4056 4406 506 6005`,
7 (n,y,y,y). `3346` and `4056` hold only their own mirrors, so under the strict reading they agree with
"no pairing" and H-021's text about `3346` is right there; round 001's claim to the contrary held only
for the loose reading.

**What it does not show.** Anything at n >= 14 (the 7 survivors are not checked there); that they are not
"pairing with a defect" (`344` pairs `{0,6}`, `{1,5}` and swaps `2`, `4` by mirror only); two-cluster
words. The fit's `d <= 6` is generous, so only "no fit" is strong. Referee: "108" is a tautology of
the definition, not an empirical result.

**Reproduce.**
```
.venv/bin/python workshop/rounds/002/experimentalist_fit.py workshop/rounds/002/experimentalist_census_n13.jsonl   # seconds
# census: 4 shards of workshop/rounds/002/experimentalist_census.py 13 --shard k/4 --out ..., ~5 min wall
```

---

## E-059 — On non-monomial parents Ladkani 2.3(c) rejects exactly the gate-refused vertices (n = 5, 6, 7)  *(annotated round 014: the "none" in this entry is depth-limited; E-086 finds gate-admitted rejections at n = 6 (distance 8) and n = 7..9 (distance 5-7), all guard-refused)*
*2026-09-30* · **n = 5 depth 2: 8 refused / 0 gate-admitted rejections; n = 6 depth 3: 214 / 0 (714 accepted, all Cartan-congruent); n = 7 depth 2: 432 / 0 (1,008 accepted); 0 skipped parents; negative control at starts 42/42, 168/168, 660/660 refused-and-False, 70, 252, 924 admitted-and-True** → H-015, E-057 · *workshop round 002, scholar, refereed by skeptic*

**The run.** Unguarded BFS over distinct algebras from the LNAs, all vertices with an arrow out, on the
non-monomial parents (commutative squares `b1 b2 = b3 b4`; 12, 194, 240 of 98, 910, 1,188 algebras).
"Gate" = `mutationIsPossibleAtVertex`; "guard" = Coxeter key of the reduced child equals the parent's.
Skipped parents (directed cycle or no base key) are now counted: 0.

**What it does not show.** A second gate-admitted rejection: there is none, so E-032's ALARM step 7
remains the only one, and `tiltingPlus` adds nothing beyond the gate in this range. Nothing for the
guard (H-015), or for n >= 10 where the gate and 2.3(c) can differ (F-038). Round 001's own runs did not
count skipped parents (expected 0, unverified).

**Reproduce.**
```
N=6 DEPTH=3 timeout 10m .venv/bin/python workshop/rounds/002/scholar_nonmono.py   # about 20 s
N=7 DEPTH=2 timeout 10m .venv/bin/python workshop/rounds/002/scholar_nonmono.py   # about 46 s
```
(needs `workshop/rounds/001/scholar_h015.py`.)

---

## E-060 — At n = 16 the offsets `{1,2}` of `4056` are two mirror-image orbits, though the Coxeter key pairs them
*2026-09-30* · **`4056`, n = 16: walked orbits `{0,3}` 19798 rows, `{1}` 20300, `{2}` 20300, `{4}` 77735, `{5}` 8134, `{6}` 1416, all closed; key classes `{0,3}{1,2}{4}{5}{6}`. Orbit(1) holds the mirror of the start of 2 and vice versa, neither holds its own mirror** → F-053, F-026, H-021, E-056 · *workshop round 002, skeptic, refereed by theorist*

**The run.** The round-001 walk repeated at n = 16 (252 s; theorist reran in 237 s with identical output)
plus a mirror test (`skeptic_mirror16.py`). Since `mirrorRow` is the relation dual (F-026) and the
mirror keeps the derived class, offsets 1 and 2 are derived equivalent by inference from one mirror
membership, not by a walk joining them. So "orbit = key class" (five cores at n = 13..15) is false at
n = 16, and F-053's "each pair is one self-dual orbit" fails for `{1,2}` there. This is the first
counterexample, from one core at one length. Also corrected: the `6600066` key sums are n - 13, and the
n = 24 scan of 585 words splits 309 one centre / 155 key class of size >= 3 / 121 no equal keys
(saved: `workshop/rounds/002/skeptic_scan_n24.txt`); E-056's "7 / 123" was wrong. "Onset" remains a
description with no mechanism.

**What it does not show.** Pairing for any core at n > 16 (key only); whether other cores split like this.

**Reproduce.**
```
timeout 10m .venv/bin/python workshop/rounds/002/skeptic_cmp.py 16 4056     # 252 s
timeout 10m .venv/bin/python workshop/rounds/002/skeptic_mirror16.py        # about 2 min
.venv/bin/python workshop/rounds/002/skeptic_scan.py 24                     # about 3 min
```

---

## E-057 — Every step the gate admits at n = 6, 7 is a tilting mutation by Ladkani's exact criterion
*2026-09-29* · **61,718 admitted steps (n = 6 depth 6, n = 7 depth 4, unguarded walk): all pass Prop. 2.3(c) of arXiv:1001.4765 and Cartan(child) = r C rᵀ; the E-032 ALARM step 7 fails both** → H-015, F-038, E-032 · *workshop round 001, scholar, refereed by skeptic*

**What prompted it.** H-015 asks for a second invariant along guarded paths.
Ladkani's Prop. 2.3(c) is an iff for a step to be a tilting complex; the
literature note recommended it in place of `isMutable`, and no entry had run it.

**The run.** For each algebra reached, every gate-admitted step, test 2.3(c) (a
rank computation, `tiltingPlus` in `workshop/rounds/001/scholar_h015.py`) and the Cartan
congruence. n = 6 depth 6: 9,476 algebras, 29,822 steps; n = 7 depth 4: 8,988
algebras, 31,896 steps; 0 failures. "Guard" in the script means Coxeter key
equal after the rewrite; it never fired, so guard-passing = gate-passing here.
Parents with a directed cycle or no base key are skipped, uncounted. The ALARM
path (`RD=1`, step 7, vertex 4): gate admits, 2.3(c) False, congruence False,
key moves. Referee negative control: at every vertex of every n = 4, 5, 6 LNA and
its relation dual, `tiltingPlus` is False at all gate-refused vertices with an
arrow (10/42/168) and True at all admitted ones (20/70/252).

**What it does not show.** Nothing about H-015: the guard is inert at these
sizes (F-038), so this says the gate is already sufficient at n <= 7, depth <= 6.
Only one non-monomial negative case (the ALARM step) tests `tiltingPlus`; the
n = 7 counts were not re-run by the referee; n = 8 depth 2 was cut unfinished.
`tiltingPlus` is not in the library and untested. The region where the guard
matters (n >= 9, depth >= 6) is untouched.

**Reproduce.**
```
timeout 10m .venv/bin/python workshop/rounds/001/scholar_h015.py 6 --depth 6 --unguarded   # 3 min 40 s
timeout 10m .venv/bin/python workshop/rounds/001/scholar_h015.py 7 --depth 4 --unguarded   # 6 min 10 s
RD=1 timeout 10m .venv/bin/python workshop/rounds/001/scholar_h015_f038.py                  # seconds
```

---

## E-056 — The Coxeter key separates the offsets of `3346` at every length, so its five orbits are real
*2026-09-29* · **`3346` never pairs (key: n = 12..20, 30, 40; orbits: 13, 14, 15); `4056` pairs offsets `o ↔ n-13-o` with the last three alone (orbits to n = 15, key beyond)** → F-053, H-021, H-020, E-052 · *workshop round 001, skeptic, refereed by theorist*

**The run.** Reduced-walk orbit partition against the partition of offsets by
`coxeterTables.lnaCoxeterKey`, for `3346` (n = 13, 14, 15), `4056` (13, 14, 15),
`45` (13, 14) and `350066`, `6600066` (13): all orbits closed (largest 17905 rows),
orbit partition = key partition in every row. Distinct keys prove distinct
orbits (the moves preserve the key), so the exceptions are not caps, walk or
gauge; equal keys only bound an orbit above. Key-only partitions: `4056` pairs
`n-13`-sum with a tail of three alone for n = 14..20, 30; `350066` has nothing
to 16 and `{4,5}` at 17; `6600066` is `{0}` at 13, `{0,1}` at 14, then pairs
of sum n - 13 (the submission said n - 14; corrected by the referee). Scan at
n = 24 of 585 words over digits 0, 3..9 (<= 4 letters): 309 with one pairing
centre, 7 with a key class of three offsets, 123 with no equal keys.
*Corrected in round 002 (E-060): the true split at n = 24 is 309 one centre,
155 with a key class of three or more offsets, 121 with no equal keys; the "7"
was the number examined, not a count.*

**What it does not show.** That the pairing of `4056` beyond n = 15 is an
orbit fact (key-only, a necessary condition); a mechanism for the onset length
(13 for `4056`, 8 for `45`, 6 for `3344`), which is description, not cause; that
the other four H-020 failures are the same (only two were reachable). The
scan's summary output was not saved.

**Reproduce.**
```
timeout 10m .venv/bin/python workshop/rounds/001/skeptic_cmp.py 14 3346 4056 45   # about 95 s
.venv/bin/python workshop/rounds/001/skeptic_cox.py 3346 12 14 20 40               # seconds
timeout 9m .venv/bin/python workshop/rounds/001/skeptic_scan.py 24                 # about 3 min
```

---

## E-055 — Census of all 139 single-cluster cores of `--max-word 4` at n = 13 under the reduced walk
*2026-09-29* · **all orbits close; "the orbit holds a mirror" is true of 129 of 139 cores, so it does not discriminate; 20 cores hold a mirror and fit no reflection** → H-021, F-053, E-052 · *workshop round 001, experimentalist, refereed by skeptic (minor revision outstanding)*

**The run.** Per core, `freeMoves.orbitReport(free = REDUCED, limit = 1500000)`
at each offset, recording offsets and mirrors held (536 orbit walks, 0 caps,
largest 4217 rows). Best-fit reflection `o ↔ s - o` allowing an overhang `d`:
d = 0: 62 cores, 1: 28, 2: 17, 3: 2, no fit (<= 6): 30. Of the 30, ten (`30xy`,
`330x` words) hold no mirror and pair nothing; twenty hold a mirror and no
reflection (`344 366 506 3033 3034 3044 3303 3346 3456 3466 3566 3606 4044 4056
4403 4404 4405 4406 4605 6005`). Every core that pairs holds a mirror. At n = 14
only seven cores were run (`45 506 3033 3035 3344 3346 4056`, 111 s): `45`, `3344`
match E-052; `3346` is five singleton orbits each holding its own mirror.

**Caveat found by the referee.** "Holds a mirror" was scored including a
mirror at the orbit's own offset. Under H-021's literal wording that refutes the
"exactly when" and contradicts its "no orbit holding a mirror" for `3346`. Under
the stricter reading (the mirror of `c@p` lies in the orbit of `c@q`, `q != p`)
`3346`, `4056` and `3033` would agree with "no pairing" and only cross-offset
cases such as `344 4044 4403` survive as counterexamples; that count has not been
run. The overhang fit is loose (d up to 6 on 4 to 7 offsets) and its code is not
in the repository; only the raw orbits reproduce from the cited script.

**Reproduce.** Script `t1.py` was left in a scratchpad (not saved); the recipe is
`batch._singleCores(4, 6, False)`, `batch._rowFor(13, c, o)`,
`freeMoves.orbitReport(13, row, free = freeMoves.REDUCED, limit = 1500000)`,
`freeMoves.mirrorRow`. About 25 min on 4 processes.

---

## E-054 — The first shape atlas: n = 8 and 9 whole, n = 10 leftovers, depth 4
*2026-09-26* · **all four instrument checks held once check 1's clause was corrected; two `n = 10` walks met at one non-line algebra under different labels, joining two orbits E-032's one-direction search left apart** → F-054, H-013, H-022

*Renumbered at merge from `E-053`, which was taken on `main` first by the 2026-09-23 night while this branch was open. The design spec, plan and commit messages from the branch use the old identifier.*

*2026-09-26, corrected before merge:* the first version said E-032's search
could not see this merge "at any depth" because it compares quivers with their
labels. `merges.py` compares lines, whose labels never mattered; what it lacks
is mixed-direction paths, and E-032 searched to depth 8, not every depth. The
candidate-merge passage and "what to run next" below are rewritten to say so.
The top-five hub lists were quoted from a report whose ties came out in
arbitrary order; they are recomputed with ties broken by key.

**Outcome.** All four instrument checks held, once check 1's clause was
corrected; meeting walks in the middle up to relabelling found one merge
among `n = 10`'s leftover orbits that E-032's one-direction search to depth 8
had not, at `n = 10` and depth 4 → F-054, H-013.

**The commands**, one census and one analysis per length (`n = 8`, `9` whole;
`n = 10` sampled, 20 rows per quipu class and every leftover):

```
python batch.py atlas 8  --depth 4              --jobs 7
python batch.py atlas 9  --depth 4              --jobs 7
python batch.py atlas 10 --depth 4 --sample 20  --jobs 6

python atlas.py 8  --depth 4               --validate --page logs/atlas-n8.html
python atlas.py 9  --depth 4               --validate --page logs/atlas-n9.html
python atlas.py 10 --depth 4 --sample 20   --validate --page logs/atlas-n10.html
```

**Per length** (`atlas-nN-census.txt` for starts/quivers, `atlas-nN.txt` for
shapes, `atlas-nN.time` for the analysis's wall clock and peak RSS):

| n | starts | quivers recorded | distinct with labels | L0 | L1 | L2 | L3 | census wall clock | analysis wall clock | analysis peak RSS |
|---|---|---|---|---|---|---|---|---|---|---|
| 8 | 429 | 96778 | 94607 | 158 | 1559 | 29298 | 29298 | 4m55s, 7 jobs | 5:06.99 | 762944 kB (0.76 GB) |
| 9 | 1430 | 432914 | 425984 | 427 | 4407 | 153148 | 153148 | 30m58s, 7 jobs | 30:02.12 | 2215240 kB (2.22 GB) |
| 10 | 835 | 324447 | 322676 | 1096 | 8665 | 196583 | 196583 | interrupted at 650/835, resumed for the remaining 185 in 8m51s on 6 jobs | 20:41.81 | 2313256 kB (2.31 GB) |

`n = 8`'s 11 classes and `n = 9`'s 20 match F-016 / F-011. `n = 10`'s census
covers 48 classes among its 835 sampled starts (the full `n = 10` count is
H-013's 43–46, now 43–45 below).

**The OOM, and its fix.** The first `n = 9` analysis was OOM-killed at 6.1 GB
resident, against a 6 GB VM limit (`dmesg`). Commit `ceca125` reads the ledger
a line at a time and keeps shape representatives as strings instead of
building them all in memory; at `n = 8` this took the analysis's peak
resident set from 2.22 GB to 0.74 GB (`atlas-n8-before.time`,
`atlas-n8-after.time`) with identical shape counts and identical validation.
Every run recorded in this table is under `ceca125`; the `n = 8` figure in the
table (0.76 GB) is a separate, later invocation of the fixed code and differs
from the 0.74 GB fix-verification figure only by ordinary run-to-run variance.
`n = 10`'s census hit the same VM during the resumed run's ancestor and was
restarted from its own ledger rather than from scratch (`atlas-n10-census.txt`
line 651: `resuming: 650 units already done, 185 to go`); no time was recorded
for the 650 units before the interruption.

**Validation, all four checks, per length** (`atlas-nN.txt`, "validation
(H-022)"):

| n | check 1 (squares) | check 2 (quipu hub) | check 3 (certificates) | check 4 (coverage) |
|---|---|---|---|---|
| 8 | 1746 returning shapes, of which 993 squares, short sides {2: 957, 3: 36}, top `2x2`, majority 2 — **ok** | skipped (check 2 is defined at n = 9 only) | 12668 checked, 0 violations — ok | 43 starts checked, 0 missing — ok |
| 9 | 6452 returning shapes, of which 4053 squares, short sides {2: 3888, 3: 165}, top `2x2`, majority 2 — ok | `P^(6)_(1,1)`, 9 leftover starts — ok | 54538 checked, 0 violations — ok | 41 starts checked, 0 missing — ok |
| 10 | 6778 returning shapes, of which 4950 squares, short sides {2: 4800, 3: 150}, top `2x3`, majority 2 — ok | skipped (check 2 is defined at n = 9 only) | 67043 checked, 0 violations — ok | 42 starts checked, 0 missing — ok |

Check 1's original wording (H-022's clause 1, "no square has a short side of
three") **failed at `n = 8`**: 36 of the 993 returning squares have a short
side of 3, not 0. They are genuine squares, not a counting error — e.g.
`405000` by `[3, 2]` and `250000` by `[-7, -8]` both reach a 3×4 square that
leads on to other lines. F-027 had counted only the intermediates of
rule-table rules, so the clause over-generalised from that narrower set. The
ruling (recorded here, not retracted as a finding since the clause was a
prediction, not a belief — see H-022's amendment below): refute the
"none" clause and relax check 1 to "the commonest returning square has a
short side of 2, and 2 is the majority short side among returning squares",
which held at all three lengths (3×k squares are 4% of returning squares at
`n = 8` and `9`, 3% at `n = 10`) — commit `a3227b3`. The run continued under
the relaxed check.

**The conservative cases did not fire.** L2 and L3 count the same number of
shapes at every length (29298 / 153148 / 196583), and no node id is a `raw:`
hash (the fallback when `fingerprint.canonicalKey` refuses a quiver), so no
canonical key was refused (counted from `logs/atlas-n*.nodes.parquet`). L3 can
only split an L2 shape, and an isomorphism-cap hit always leaves two L3 keys
over one L2 shape (the quiver hit the cap against a representative whose L2
graph is isomorphic to its own); since nothing was split, there were no cap
hits and no conservative misses at these lengths — and L3 never refined L2
at `n ≤ 10`, depth 4: here the relation skeleton already determined the
algebra. (A pair that L3
does split is constructed in `tests/test_shape_keys.py`,
`test_L3_splits_what_the_L2_skeleton_joins`, so the equality is a fact about
these walks, not about the keys.) `atlas.py` now prints both counts.

**Top five L2 hubs per length**, ordered by classes, then starts, then key
(recomputed from the parquet tables with ties broken by key; `describe`
abbreviated to the arrows and the first two relations; classes / starts /
return rate):

*n = 8* — the top five, and every hub tied with the fifth (12 in all at 21
starts or more), are single-class, single-orbit:

* `1->2 2->4 3->7 4->5 5->6 6->3 6->8 8->7` (zero 2-4-5; zero 4-5-6-8; …) — 1 class / 24 starts / 0.50
* `1->3 2->1 2->5 3->4 4->6 5->3 6->8 8->7` (zero 1-3-4-6; comm 2-1-3=2-5-3; …) — 1 / 24 / 0.50
* `1->2 2->6 3->1 3->4 4->6 5->7 6->5 7->8` (zero 2-6-5; comm 3-1-2-6=3-4-6; …) — 1 / 23 / 0.61
* `1->3 2->1 3->4 4->5 4->8 5->6 7->6 8->7` (zero 2-1-3; zero 3-4-5; …) — 1 / 23 / 0.61
* `1->5 2->1 2->4 3->2 5->6 6->7 7->8` (zero 1-5-6; zero 2-1-5; …) — 1 / 21 / 0.38, first by key of eight hubs tied at 21 starts

*n = 9* — six hubs tie at 31 starts, all single-class, single-orbit, return
rate 0.29; the first five by key:

* `1->3 2->1 3->4 4->5 5->6 6->8 8->7 9->8` (zero 2-1-3; zero 3-4-5; …)
* `1->3 2->1 3->5 4->3 5->6 6->7 7->9 9->8` (zero 2-1-3; zero 3-5-6; …)
* `1->5 2->3 3->1 3->4 5->6 6->7 7->9 9->8` (zero 1-5-6; zero 2-3-4; …)
* `1->5 2->1 2->4 3->2 5->6 6->7 7->8 8->9` (zero 2-1-5; zero 3-2-4; …)
* `1->4 2->3 3->1 4->5 5->6 6->7 7->8 9->7` (zero 3-1-4; zero 4-5-6; …)

*n = 10* — six hubs tie at two classes and 5 starts; the top five by key all
have `leftoverShare = 1.00`: they are reached only from the sampled leftovers,
two orbits and two classes apiece — every one of them `orbit:03345000` and
`orbit:33460000`, the `C(2,4,5)` pair E-032 already merged — `firstDepth 3`,
`returnRate 0.00`:

* `1->2 1->5 2->3 3->4 4->6 4->10 5->4 6->7 7->8 9->8 10->9` (comm 1-2-3-4=1-5-4; zero 2-3-4-6-7; …)
* `1->2 2->6 3->1 3->4 4->6 5->10 6->5 6->7 7->8 8->9 9->10` (zero 2-6-5; zero 2-6-7; …)
* `1->2 1->4 2->3 3->5 3->10 4->3 5->6 6->7 7->8 9->8 10->9` (comm 1-2-3=1-4-3; zero 2-3-5-6-7; …)
* `1->2 2->8 3->1 3->4 4->5 5->6 6->8 7->10 8->7 8->9 9->10` (zero 2-8-7; zero 2-8-9; …)
* `1->2 2->7 3->1 3->4 4->5 5->7 6->10 7->6 7->8 8->9 9->10` (zero 2-7-6; zero 2-7-8; …)

**What the leftover hubs show.** `n = 8` has no leftover-hub entries at all
(no leftovers to have them). The report's top 30 leftover hubs at `n = 9`
(the report's own `--top 30` cutoff, not a count of how many exist) are every
one at `leftoverShare = 1.00` and none reaching further than 6 of the 9
leftover starts — far short of the 24–31 starts the main hubs reach, so the
leftovers huddle together but do not bridge out to the quipu-covered classes.
`n = 10`'s sampled leftovers show the same pattern at a larger scale: its
leftover hubs top out at 17 of the sampled leftover starts, again all
`leftoverShare = 1.00` — the leftovers keep meeting each other, never a line
already covered.

**The commonest cycles through a line** (`line -> shape -> line`, top counts):
`n = 8` peaks at 20 (`L2:ed499de5:0`), 19, 19, 16, 16; `n = 9` peaks at 26
(`L2:2d395264:0` and `L2:9a92c449:0`), 23, 23, 22, 22; `n = 10` peaks at 10
(four shapes tied, including `L2:c1f1ebd0:0` and `L2:e4f8a613:0`), then a
long plateau at 9. The counts scale with the number of starts, not the
length: `n = 9` (1430 starts) has the highest peak, `n = 10` (835 sampled
starts) the lowest.

**Candidate merges per length, with paths.** `n = 8`: 0. `n = 9`: 0. `n = 10`:
3, all replayed and confirmed by `replay`, and each also re-checked by
rebuilding both ends with `mutation.quiverMutationAtVertices` and comparing
them label-exactly and through an explicit vertex map
(`atlas-n10-merges-verified.txt`, from a script under `logs/` that is not
committed; it uses the key's own `relabel` and `canonicalKey`, so it is
independent of the ledger, not of the key):

* `orbit:03033030` (member `30330300`, path `[7]`) ~ `orbit:30330400` (member
  `30330400`, path `[8, 7]`) — not label-exact equal; same Coxeter polynomial;
  vertex map `{7: 10, 8: 9, 9: 7, 10: 8}`. The meeting point is not a line:
  two right walks meet in the middle, and relabelling is needed only because
  a non-line quiver cannot be renumbered to a row as a line can. E-032's
  `merges.py` never meets walks; it walks one direction from each member
  (right mutations, or left ones via the relation dual) and collects the lines
  reached, to depth 8. This merge needs a mixed path, which it could not take:
  from `30330300`, `[7, -9, -10]` reaches, in three guarded steps, a line that
  `lnaMoves.asRelLengths` reads as `30330400` — a second certificate of the
  merge, independent of the atlas and its key
  (`tests/test_shape_atlas.py::test_the_n10_merge_is_also_a_mixed_path_between_lines`,
  with the replay and the vertex map in the two tests beside it). It joins `03033030`'s orbit (4 members) to
  `30330400`'s (2 members), two of the four orbits E-032 reported as "all four
  stayed apart to depth 8" in the polynomial group
  `λ^10 + λ^9 − 2λ^8 − 3λ^7 + λ^6 + 4λ^5 + λ^4 − 3λ^3 − 2λ^2 + λ + 1`
  (which also holds `30340030`, 2 members, and `30440030`, 1 member,
  unaffected).
* `orbit:03345000` (member `05040330`, path `[4, 3, 7, 2]`) ~
  `orbit:33460000` (member `60504030`, path `[-10, -7, -2]`) — the `C(2,4,5)`
  pair E-032 already found at depth 7 (`05040330 -> 33460000`); the atlas
  reproduces it from depth-4 walks.
* `orbit:34504030` (path `[4, 1, 2]`, 3 mutations) ~ `orbit:50505000` (path
  `[-8, -7, -3, -7]`, 4 mutations) — F-037's pair, found there at depth 7; the
  atlas reproduces it from depth-4 walks.

Only the first is new; the other two were already known merges, now found
again from a shorter, depth-4 walk rather than the depth-7 search that found
them originally.

**What it cost.** Census: roughly 34 core-minutes at `n = 8` (4m55s x 7
jobs), 3.6 core-hours at `n = 9` (30m58s x 7 jobs), and 53 core-minutes for
`n = 10`'s last 185 starts (8m51s x 6 jobs) plus an unrecorded amount for the
650 before the VM died. Analysis: 276.62s + 1736.32s + 1190.82s of user time
(about 53 minutes total, single-threaded), peaking at under 2.4 GB resident
at every length under the streaming fix.

**What to run next.** Depth 5 at `n = 10`, now that depth 4 already found one
new merge among the leftovers; `n = 11` with sampling, the same way `n = 10`
was sampled here; and give `merges.py` the kind of path that found this merge.
Either let it take mixed-direction paths (the three-step `[7, -9, -10]` is
within any depth it already runs), or let it meet walks in the middle up to
relabelling — the atlas's L3 key is what makes a meeting point that is not a
line usable at all, since only a line can be renumbered to a row.

Reproduction: the six commands above; `logs/atlas-n8.txt`, `atlas-n9.txt`,
`atlas-n10.txt` for the reports; `atlas-n8.time`, `atlas-n9.time`,
`atlas-n10.time` for wall clock and peak RSS; `atlas-n8-before.time` /
`atlas-n8-after.time` for the OOM fix comparison; the three
`test_the_n10_merge_*` tests in `tests/test_shape_atlas.py` for the merge
(seconds, no census needed); the hub lists above from
`logs/atlas-n{8,9}-d4-s0-r0.*.parquet` and `logs/atlas-n10-d4-s20-r0.*.parquet`
through `shapeAtlas.shapeMeasures(tables, 2)`, non-lines, first five rows.

---

## E-053 — Every census from 13 to 18 finished, none undecided, and the night was 83 percent idle
*2026-09-24* · **all ten shared censuses of E-051's line closed every placement at `--orbit-limit 500000` within 2.5 hours; H-020 holds in 12064 of 12064 cross-length comparisons at 13 to 18; a separated pair is exactly the worse of its halves in 5948 of 5948; `sample 17` at 500000 closed every leftover: 72.2% +- 0.8** → H-020, H-018, H-019, H-021, E-051

The line was `OVERNIGHT.md`'s "Tonight" of 2026-09-23: ten shared censuses and
two samples, one worker each, nine hours, started 22:39.

| job | placements | inside | outside | undecided | reused | wall clock | peak RSS |
|---|---|---|---|---|---|---|---|
| `cores 14 --max-word 6 --min-word 6 --gaps ,` | 7380 | 3893 | 3487 | 0 | 1100 | 7 min | 173 MB |
| `cores 15 --max-word 4` | 2244 | 1304 | 940 | 0 | 1870 | 14 min | 193 MB |
| `cores 15 --max-word 5 --min-word 5 --gaps ,` | 3079 | 1766 | 1313 | 0 | 612 | 12 min | 190 MB |
| `cores 16 --max-word 4` | 2637 | 1475 | 1162 | 0 | 1425 | 39 min | 311 MB |
| `cores 16 --max-word 2 --pair-word 3 --gaps 5,6` | 4487 | 3656 | 831 | 0 | 93 | 22 min | 224 MB |
| `cores 17 --max-word 4` | 3031 | 1646 | 1385 | 0 | 1234 | 79 min | 578 MB |
| `cores 17 --max-word 2 --pair-word 2 --gaps 5,6` | 762 | 543 | 219 | 0 | 562 | 43 min | 324 MB |
| `cores 17 --max-word 3 --max-arrows 8 --gaps ,` | 894 | 531 | 363 | 0 | 388 | 33 min | 258 MB |
| `cores 18 --max-word 4` | 3424 | 1817 | 1607 | 0 | 160 | **2 h 29 min** | **1489 MB** |
| `cores 18 --max-word 2 --pair-word 2 --gaps 5,6` | 963 | 633 | 330 | 0 | 152 | 1 h 36 min | 668 MB |
| `sample 15 --walk shared --orbit-limit 500000` | 20000 draws | | | | | **41 min** | -- |
| `sample 17 --orbit-limit 500000` (plain) | 3030 of 20000 | | | | | 9 h, cut by budget | -- |

(All `--orbit-limit 500000`. "Reused" is E-051's cross-ledger reuse. Samples do
not record `maxRssMB`.)

**Not one placement undecided, at any length.** Every outside verdict is a
closed orbit. The largest: `360046@3` at `n = 18`, **430492 rows** (86 percent
of the cap, 356 s, and the census's peak memory was past a gigabyte from it on);
`45@2` at 18, 355328 rows in 1009 s; at 17 the largest is 152136. The largest
walk that ended **inside** is 4579 rows at 18 and 1489 at 17 -- every
certificate on record is found within 5000 rows, so the cap still buys outside
verdicts only.

**H-020, now with every length from 13 to 18 complete.** Joining every shared
ledger of each length (row or mirror; no two ledgers disagree on any row), and
comparing each core's slide at every pair of lengths where the shorter slide
has three offsets or more: **12064 of 12064 single-cluster comparisons hold**
(same head, same tail, interior all outside), and so do **1544 of 1544**
two-cluster ones -- under the shared walk the pair words drift no more than the
single ones do, where the plain walk had them break the law 31 times (E-046;
the breaking half was always a `35` or `36`, which the reduced walk places
everywhere). No slide at any length from 13 to 18, of any word in any catalogue
(up to six letters, relations up to eight arrows), holds an inside in its
interior. At `n = 18` the single-cluster mixed slides have

| (head, tail) | (0,1) | (0,2) | (1,0) | (1,1) | (1,2) | (2,0) | (2,1) |
|---|---|---|---|---|---|---|---|
| cores | 92 | 40 | 46 | 13 | 3 | 106 | 3 |

so both numbers are at most 2, and **never both 2**: `45`, `46`, `56` are the
only (1,2) and their mirrors `504`, `6004`, `605` the only (2,1). At `n = 16`,
whose catalogue also holds the five-letter words, the same seven cells and no
others.

**H-021 cannot be tested from slides.** Every mixed slide is `i^h o^m i^t` with
`|h - t| <= 2`, so every one of them is a palindrome after stripping at most two
insides from one end -- which is what H-020 already says. The conjecture is
about which offsets share an orbit, and the ledgers do not record that.

**H-018, two clusters with a free arrow between them.** Each half looked up
alone at its own offset in the same length's single-core ledgers:

| n | both halves inside | one half outside | both outside | pair inside with an outside half |
|---|---|---|---|---|
| 16 (`--pair-word 3`) | 3595, **all inside** | 805, all outside | 7, all outside | **0** |
| 17 | 477, all inside | 194, all outside | 3, all outside | **0** |
| 18 | 562, all inside | 290, all outside | 15, all outside | **0** |

**5948 of 5948 separated pairs are exactly the worse of their halves.** The
`--pair-word 3` census is the first with three-vertex halves genuinely apart,
and it has no rescue either. E-047's rescues (all by a `35` or `36` half) were
the one-way free move's.

**H-019, the leftover rate.**

* `sample 17 --orbit-limit 500000`, plain walk: 3030 draws, **72.2% +- 0.8**
  leftover, **every leftover orbit closed** (largest 394399 rows, 79 percent of
  the cap). On the 1131 draws shared with the 20000-row ledger, all 259 capped
  there are closed leftovers here and no draw changes class: E-048/E-051's
  22.9 percent capped share was entirely outside, and the "72.5 if it closes"
  of H-019 is 72.2 measured.
* `sample 15 --walk shared --orbit-limit 500000`: 20000 draws, **56.9% +- 0.4**,
  every orbit closed. On the 1444 draws shared with the plain 100000-row
  ledger, the reduced walk moves **9 of 829** plain leftovers to `moves` (1.1
  percent of them, 0.6 points of the rate) and nothing else changes. So the
  plain series is a faithful upper bound, off by well under a point at 15.
* The series, closed orbits only: 16, 28, 39.9, --, 57.4 (56.9 shared), --,
  **72.2** at `n = 11` to 17. What the moves place: 84, 72, 60, 43, 28 --
  a factor of about 0.82 per unit of length from 13 to 17. Carried on, that is
  about 19 percent placed (81 leftover) at `n = 19`.
* By the draw's largest overlap, the leftover share rises at **every** overlap
  from 15 to 17 -- 27 → 40 percent at overlap 2, 61 → 69 at 3, 76 → 84 at 4,
  83 → 90 at 5 -- so the rise is not the long lengths drawing more overlap; it
  is each overlap being placed less often, which is H-018's "placement, not
  overlap" read off a uniform sample.

**Where the time went -- the efficiency lessons.**

* **The night was 83 percent idle.** Eleven of twelve jobs exited 0 by 01:08;
  of 108 worker-hours about 18 were used. Only `sample 17` ran to the budget,
  and it ran the plain walk.
* **The shared sample is about a hundred times the plain one.** `sample 15`
  shared: 0.12 s a draw (median closed leftover walks 2 rows -- it stops on a
  class an earlier draw closed). `sample 17` plain at 500000: 10.7 s a draw.
  E-051's 100000-row plain `sample 15`: 133 s a draw. Every sample from now on
  should be `--walk shared`.
* **Concurrent censuses of one length walk the same heads.** Reuse only sees
  what another ledger has already *written*, and the costly placements are at
  the front of every catalogue. `45@2` at `n = 17` was walked three times at
  once (the `--max-word 4`, the pair and the eight-arrow censuses, 294 s each),
  and at 18 twice (1009 s each). Rows walked in more than one ledger: 2090 of
  9125 walking seconds at 17, 2077 of 14552 at 18. `--min-word 3` drops the
  single cores from a pair census (8502 → 8414 placements at 17) and is the
  cheap fix for that one.
* **Memory grows with the orbits, not the placements.** The `n = 18` census
  went from 280 MB to 1489 MB, and most of the jump was one 430492-row orbit.
  At `n = 19` the same core's orbit is likely past a million rows, so a census
  there wants the cap raised and WSL's share of memory raised with it.
* Sample rows carry no `maxRssMB`, and a shared sample keeps every closed
  orbit it walked; that is the one number tonight's line cannot watch.

**Two trials at `n = 19`, to size the next night** (2026-09-24 morning, ten
minutes each, into the ledgers tonight's line continues). `cores 19 --max-word
4 --orbit-limit 2000000`: 57 placements, and `45@2` **closes at 468379 rows**
in 590 s at 310 MB -- the sequence 77868, 122823, 355328, 468379 from 16 to
19. `sample 19 --walk shared --orbit-limit 1000000`: 6 draws in 13 minutes, 415
MB, and draw 5, `34040500330000020`, whose largest overlap is **2**, walked
past a million rows without closing (700 s). At 17 no leftover orbit reached
400000.

Reproduce:

```bash
python batch.py cores 18 --max-word 4 --orbit-limit 500000 --summary
python batch.py cores 18 --max-word 2 --pair-word 2 --gaps 5,6 --orbit-limit 500000 --summary
python batch.py sample 17 --count 20000 --orbit-limit 500000 --summary
python batch.py sample 15 --count 20000 --walk shared --orbit-limit 500000 --summary
```

The cross-length comparison and the half-by-half table join the ledgers on row
names (a row and its mirror) with `batch._latest`, `batch._mirror` and
`batch._rowFor`; neither is printed by `--summary`.

---

## E-052 — The outside band of a core is its reflection pairs
*2026-09-23* · **under the reduced walk the outside offsets of `45` fall into closed orbits `{o, n - 8 - o}`, one per pair, at every length from 12 to 17; the same pairing holds for seven more cores and fails for `3346`** → F-053, H-021, H-020, F-051

**What prompted it.** Last night's shared census at `n = 16` called `45` at
offsets 2, 4 and 6 undecided and 3, 5 and 7 outside, and the outside ones after
the first closed in a few rows each -- as though some offsets shared an orbit
and others did not. F-051 had `45` at 1 and 5 in one plain orbit at `n = 14`
and read it as "the interior is one orbit".

**The run.** For each offset of a core, the reduced walk alone
(`freeMoves.orbitReport(free = REDUCED)`) to closure or a certificate, and which
other offsets' rows the orbit holds. With the faster rule lookup of E-051 this
is seconds at 13 and minutes at 17:

| n | `45` orbits of the outside band (rows) | inside |
|---|---|---|
| 12 | {1,3} 740 · {2} 1766 | 0, 4, 5 |
| 13 | {1,4} 1127 · {2,3} 4217 | 0, 5, 6 |
| 14 | {1,5} 1636 · {2,4} 11820 · {3} 2179 | 0, 6, 7 |
| 15 | {1,6} 2290 · {2,5} 18157 · {3,4} 18416 | 0, 7, 8 |
| 16 | {1,7} 3114 · {2,6} 77735 · {3,5} 16174 · {4} 26919 | 0, 8, 9 |
| 17 | {1,8} 4135 · {2,7} 122673 · {3,6} 57828 · {4,5} 62128 | 0, 9, 10 |

Every orbit closed, so `45` is `i o^(n-9) i i` at every length to 17 -- H-020's
head 1, tail 2 -- under the reduced walk, where the census had it undecided at
16 and 17. (At `n = 18` the census trial of E-051 closed `45@2`, `@3` and `@4`
at 355328, 44100 and 157281 rows.) Each orbit holds exactly two offsets, `o`
and `n - 8 - o`, and **its own mirror**: the row of `45@o` and the row of
`504@(n - 7 - o)`. The inside offsets pair the same way (`0` with `n - 8`), and
the one offset the reflection cannot reach, `n - 7`, is the extra inside at the
sink. That is why `45`'s tail is its head plus one.

**Other cores, at `n = 13` and 14:**

| core | pairs sum to | orbits at 14 |
|---|---|---|
| `46`, `56` | `n - 9` | {1,4} 11820 · {2,3} 7758 |
| `505` | `n - 8` | {1,5} 11820 · {2,4} 790 · {3} 2471 |
| `555` | `n - 8` | {1,5} 1636 · {2,4} 11820 · {3} 2179 |
| `556` | `n - 10` | {0,4} 1636 · {1,3} 11820 · {2} 2179 |
| `3344` | `n - 6` | {2,6} 1636 · {3,5} 11820 · {4} 2179 |
| `3345` | `n - 9` | {0,5} 213 · {1,4} 3988 · {2,3} 3586 |
| `666` | `n - 9` | {1,3} 2116 · {2} 962 *(13 only)* |
| `4056` | -- | {0,1} 7758 · {2} 11820 |
| `3346` | **none** | five orbits, one per offset |

So the pairing is not special to `45`. The same few orbits recur across cores
of one length -- 1636, 11820 and 2179 rows at `n = 14` hold `45`, `555`, `556`,
`3344` and part of `505` and `46` -- which is F-051's "many cores share it" seen
one reflected pair at a time. `3346` is the exception: every offset its own
orbit, none holding another offset. `4056` pairs 0 with 1 and leaves 2 alone.

Reproduce: `freeMoves.orbitReport(n, batch._rowFor(n, core, o), free =
freeMoves.REDUCED, limit = 1500000)` for each offset, and test which other
offsets' rows lie in the returned set. `tests/test_reduced_walk.py` pins `45`
at 13.

---

## E-051 — Two nights, one of them mostly wasted, and a walk thirty to eighty times faster
*2026-09-23* · **the shared census stalled from `n = 15` on walks capped at 20000 rows; the rule lookup was 90 percent of a walk and is now 59x faster; the census reuses other ledgers' verdicts and never walks a capped class twice** → H-020, H-019, H-018, F-053

Two `overnight.py` lines from `OVERNIGHT.md`, both run to their nine hours.

**The night of 2026-09-22** ran the line E-050 called superseded (plain walk):
`cores 13` and `cores 15 --max-word 4` finished (1512 and 2343 placements; 0
and 29 undecided), `cores 17 --max-word 2 --pair-word 2 --gaps 5,6` finished
(762 placements, 18.8 core-hours on three workers), and the two samples went on.

**The night of 2026-09-23** ran E-050's "tonight" line: ten shared censuses and
two samples, one worker each.

| census (shared) | done / placements | inside | outside | undecided | where the 9 h went |
|---|---|---|---|---|---|
| `13 --max-word 4` | 1457 / 1457 | 955 | 502 | 0 | 0.55 h, done |
| `14 --max-word 4` | 1850 / 1850 | 1135 | 715 | 0 | 2.0 h, done |
| `14 --max-word 5 --gaps ,` | 3330 / 3330 | 2048 | 1282 | 0 | 1.8 h, done |
| `15 --max-word 4` | 1682 / 2244 | 1071 | 583 | 28 | 4.1 h on the 28 undecided |
| `16 --max-word 4` | 410 / 2637 | 338 | 36 | 36 | 7.4 h on the 36 undecided |
| `16 --max-word 5 --gaps ,` | 410 / 4634 | *the same 410* | | | *all of it duplicated* |
| `17 --max-word 4` | 371 / 3031 | 318 | 23 | 30 | 6.8 h undecided |
| `18 --max-word 4` | 172 / 3424 | 131 | 3 | 38 | 8.8 h undecided |
| `17 --max-word 2 --pair-word 2 --gaps 5,6` | 286 / 762 | 242 | 19 | 25 | 6.0 h undecided |
| `18 --max-word 2 --pair-word 2 --gaps 5,6` | 186 / 963 | 148 | 4 | 34 | 7.8 h undecided |

**What went wrong, three ways.**

* **The cap, again.** From `n = 15` up, 75 to 97 percent of each census went on
  placements that hit the 20000-row cap -- 520 to 860 s each -- and got no
  answer. The shared walk walks plain *then* reduced, each to the cap, so an
  undecided placement costs two capped walks, the second at the reduced walk's
  higher price per row. It is the reduced phase that caps: `45@2` at `n = 16`
  closes its plain orbit in 133 rows and its reduced one at 77735 (E-052). The
  plain census had these as `outside` at 20000; the shared one could not.
* **The same capped class, twice.** `45@2` and `45@6` at `n = 16` are one class
  (E-052), and each was walked to the cap in turn: a capped walk left nothing
  behind for a later start to find.
* **One census inside another.** A `--max-word 5` catalogue begins with the
  whole `--max-word 4` one, sorted by length, so the two `n = 16` jobs did the
  same 410 placements side by side, verdict for verdict, and two of twelve
  cores did nothing new all night. At `n = 14` the `--max-word 5` run redid
  most of what the `--max-word 4` run did beside it.

**The fix that mattered: the rule lookup.** A profile of a reduced walk at `n =
17` put 90 percent of the time in `lnaMoves.rewritesOf`, which tried each of the
1844 rules at every window: about 5400 `matchesAt` calls per row, each building
two `set`s. A rule's window holds exactly its left-hand side, so its first
relation sits on one of the row's own relations. `lnaMoves.matchingWindows`
indexes the rules by that first relation's length, tries only the windows the
row's relations anchor, and checks a match by comparing the run of relations
from there (starts and ends both increase, so the relations meeting a window
are a run of the list). Same pairs, same order, so every walk visits its rows
in the order it always did.

| | before | after |
|---|---|---|
| `rewritesOf`, 4500 random rows at `n = 4..18` | 19.4 s | 0.33 s (**59x**), identical lists |
| plain walk, `45@3` at `n = 17` | 67 rows/s | **5600 rows/s** |
| reduced walk, same start | 88 rows/s | **2500 rows/s** |
| shared census `13 --max-word 4`, one core | 1987 s | **32 s**, 0 of 1457 verdicts differ |
| shared census `14 --max-word 4`, one core | 7221 s | **117 s**, 0 of 1850 verdicts differ |

**Three changes to the census, with it.**

* **A capped walk's class is remembered** (`SharedWalk.isCapped`): a later start
  an earlier capped walk passed through is `undecided` by `shared cap` at no
  cost. Its rows are the earlier start's class, so the answer can only be that
  class's.
* **Verdicts are reused across the ledgers of one length** (`--no-reuse` turns
  it off). A census looks in every other `cores-n<n>-*` ledger for the row or its
  mirror: `inside` from any of them (a certificate is a certificate), `outside`
  only from the same walk family (shared and reduced agree, plain is weaker),
  `undecided` only from the same family at limits at least as large. Under the
  shared walk every reused `inside` also seeds the walk, so a later walk stops
  at its class -- most of what a resumed census used to lose with its memory.
  Rows it takes say `"by": "reused"` and name the ledger; the other ledgers are
  re-read every ten minutes.
* **`--min-word`**, a filter: `--max-word 5 --min-word 5` asks the five-letter
  words only, into the same ledger as the whole `--max-word 5` census.

Each row now carries `maxRssMB`, since the nights run on WSL's share of the
laptop's memory (about 6.8 GB of 13.7).

**Sized by a trial** of twelve minutes per census, one core each, at
`--orbit-limit 500000`, reusing last night's ledgers: `16 --max-word 4` reached
1476 of 2637 placements (458 walked, 1018 reused) with **no** undecided; the
`n = 17` pairs at gaps 5,6 walked 150 with none undecided; `n = 18` reached
`45@2`, whose reduced orbit **closes at 355328 rows** in 510 s. Peak memory
235, 227 and 280 MB. Every inside answer on record for a single-cluster
placement came within 2300 rows (10700 for a pair), so the cap buys outside
verdicts only, and 500000 is enough for every `45` orbit to `n = 18`.

**What the nights say, read with the rest.**

* **H-020 under the reduced walk.** At 13 and 14 both shared censuses are
  complete, and no single-cluster slide holds an inside in its interior. Over
  every pair of lengths from 13 to 18, **1192 comparisons** of complete slides,
  1186 hold; the 6 that fail are all at `n = 13`, for words of six or seven
  letters whose slide there is one or two offsets long (`350066` `ii` → `iio`,
  `6600066` `i` → `oo`). `35`, `36` and `404` are inside at every offset at every
  length from 13 to 18 -- the reduced walk removes their plain outside bands, as
  E-049 found at 11 and 12. `4056` is `ooii`, `oooii`, `ooooii` at 13 to 15:
  F-052's `oii` at 12 was below the length where the law starts.
* **Five-letter cores.** `14 --max-word 5 --gaps ,` (last night) and `13
  --max-word 5 --gaps , --orbit-limit 200000` (a check of the reuse today: 2680
  placements in under two minutes, 1087 of them reused) are both complete, and
  neither has a slide with an inside in its interior.
* **Two clusters with a free arrow** (H-018, E-047). Plain walk, `n = 17`, gaps
  5 and 6, complete: when both halves are inside alone the pair is inside **330
  of 330** times. The plain walk also rescued 62 pairs with an outside half --
  and **every rescued half is a `35` or a `36`** (36 and 26), which the reduced
  walk places at every offset. Under the shared walk at 17 and 18 so far, 217
  pairs with both halves inside are all inside and **no half is rescued**: each
  pair not inside has a half that is outside or undecided alone. E-047's
  rescues look like an artifact of the one-way free move.
* **The leftover rate** (H-019). `sample 15 --orbit-limit 100000`, 1444 draws:
  **57.4% +- 1.3**, every leftover orbit **closed** (the largest at 60852 rows,
  128 of the 942 closed walks past 20000). E-045's 48.8% closed plus 9.2%
  capped is 58.0%, so at `n = 15` the capped draws were all outside. `sample
  17` at 20000, now 1131 draws: 49.6% closed, 22.9% capped, 72.5% in all.

Reproduce:

```bash
python batch.py cores 16 --max-word 4 --summary
python batch.py cores 17 --max-word 2 --pair-word 2 --gaps 5,6 --walk plain --summary
python batch.py sample 15 --count 20000 --orbit-limit 100000 --summary
```

The half-by-half table and the cross-length comparison join the ledgers on row
names; neither is printed by `--summary`.

---

## E-050 — A census that shares what each walk settles
*2026-09-22* · **the reduced walk's verdict on every placement at `n = 11` and 12, at a thirtieth of its cost and a ninth of the plain census's; sharing does not survive being split over workers** → F-052, H-020, F-051

**The idea.** Asked in response to E-049: once one placement is settled, all
its aliases and its mirror are settled too, so the census need not keep to the
reduced cores; it should use every move to the fullest. Every move, the free
move and the relation dual is an equivalence, so what a walk learns is about a
*class*. "Inside" spreads both ways: every row a walk passes through is in its
start's class, so a certificate for any of them is a certificate for all.
"Outside" is directional, but a closed orbit's rows are each known to reach
nothing, so a later walk need not expand them (F-051's cache).

**First, the question as asked: are some aliases faster?** From E-049's
per-placement data, grouping each alias by where its two-arrow relations sit
relative to the first relation of its core:

| where the `2`s are | aliases | inside with the bare core outside | both inside: alias faster |
|---|---|---|---|
| one vertex before the core (`-1`) | 285 | 15 | 8 of 218 |
| two before (`-2`) | 70 | 2 | 0 of 63 |
| two and one before (`-2,-1`) | 70 | 2 | 4 of 63 |
| three after (`+3`) | 13 | 0 | 0 of 13 |

So no decoration makes an answer the bare core already gets come faster -- 12
of 357, and on average the alias walks slightly *more* rows. What a `2` right
in front of the core does is reach answers the bare core does not reach at all.
The reduced walk's slowness is not the aliases' doing either: on the classes
that come out inside it spent 430 s at `n = 11` and 1450 s at 12, where the
fastest plain member of each class took 94 s and 166 s in all. It was its order
of search and the price of each step.

**The shared walk.** `freeMoves.SharedWalk`: a union-find over classes keyed by
`min(stripped row, its mirror)`; a set of rows known to lie in closed orbits
without a certificate, one per phase; each unit walks plain, then reduced only
if the plain walk closed. A walk stops at the first row whose class is inside
and skips every row already in a closed orbit. A unit whose class a later unit
shows to be inside is listed in that unit's `promotes`, and `--summary` applies
it. One process, catalogue order, every placement including aliases, mirror
pairs asked once:

| n | plain census | reduced census | shared, plain phase | shared, reduced phase | agrees with reduced |
|---|---|---|---|---|---|
| 11 | 464 s | 950 s | 18 s | 14 s, on 146 left | **709 of 709** |
| 12 | 1516 s | 5628 s | 75 s | 92 s, on 313 left | **1063 of 1063** |

The plain phase alone already gives the reduced walk's verdict on all but 5 and
14 placements; the reduced phase closes those, finding 3 and 7 certificates and
closing the rest. Putting the aliases first changes nothing but a few cached
answers. No promotion happened at either length: every placement's verdict was
settled by the time it was asked.

**Sharing does not survive being split.** Through `jobs.runTask` at `n = 12`:
one worker 170 s; four workers, units dealt one at a time, 147 s of wall clock
and 585 s of work; four workers dealt contiguous runs of the catalogue, 158 s
and 601 s. The orbits are shared *across* words -- F-051's 484-row orbit holds
`45`, `504` and `555` -- so every worker walks the big ones again whichever way
the units are dealt. A shared census is one worker per census, and the cores go
to running more censuses.

**At `n = 14`**, one worker, the whole `--max-word 4` catalogue (1850
placements after the mirror): **2745 s** of wall clock and 187 MB at most;
1135 inside, 715 outside, none undecided. The plain census of the same length
(2148 placements, both halves of each mirror pair) took 9.9 core-hours on the
laptop, which is about 5.8 on this machine, so the shared census is about
**7.6x** cheaper at 14 against 8.9x at 12 -- it grew sixteenfold from 12 to 14
where the plain one grew fourteenfold. The `45` slide is `ioooooii`, head 1 and
tail 2, as under the plain walk. Whether every verdict equals the reduced
walk's was not checked at this length: the reduced census alone would take the
better part of a day here.

Reproduce:

```bash
python batch.py cores 12 --max-word 4 --jobs 1            # the shared census
python batch.py cores 12 --max-word 4 --walk reduced --no-mirror --jobs 4
```

The comparison joins the two on each placement's class. `tests/test_reduced_walk.py`
pins it at `n = 11` for the `--max-word 3` catalogue.

---

## E-049 — A core and the same core with a two-arrow relation, walked both ways
*2026-09-22* · **the plain walk gave one derived class two verdicts 19 times at `n = 11` and 12; walked as one state, 60 placements move from outside to inside and none the other way; the census also asks every mirror pair twice** → F-052, H-020, F-051

**The question.** F-051 lists `45` at offset 1 and `245` at offset 0 as two of
"four different cores" in one orbit. They are one LNA up to a relation of two
arrows, so one derived class by the free move (F-028). Does the census treat
them as one, and what does asking both cost?

**How often it happens.** Under `--max-word 4 --gaps 1,2,3` a word holding a
`2` is its stripped word at another offset, and that stripped row is always
another placement of the same catalogue:

| n | 11 | 12 | 13 | 14 | 15 | 16 | 17 |
|---|---|---|---|---|---|---|---|
| placements | 859 | 1262 | 1705 | 2148 | 2591 | 3034 | 3477 |
| holding a two-arrow relation | 189 | 249 | 309 | 369 | 429 | 489 | 549 |
| stripped row also in the census | 189 | 249 | 309 | 369 | 429 | 489 | 549 |

Five of E-045's six undecideds -- `245`, `2045`, `2245`, `2555`, `2556` -- are
such words: `45` at one or two offsets further on, `555` and `556` at one.

**The two did not get the same verdict.** Every alias and its stripped
placement were run through `_verdictFor` at `n = 11` and 12 with the default
limits. **6 of 189 and 13 of 249 disagree**, always the same way round: the
alias `inside`, the stripped row `outside`. The smallest: `404` at offset 1 of
`n = 11` has **no move at all** (a closed orbit of one row), while `2404` at
offset 0 reaches an almost separate row in nine. The cause is that
`freeMoves.movesFrom(free = True)` only deletes two-arrow relations. The free
move is symmetric and the walk made it one-way, and the added relation is
exactly the spectator a rule needs (F-023).

**Walked as one state.** `freeMoves.REDUCED`: every state is a reduced row, and a
step is a move out of it or out of it with one two-arrow relation added,
stripped again. Every reduced placement at `n = 11` and 12 was run under both
walks and compared with the best verdict any of its aliases had under the plain
walk:

| n | placements, plain | reduced | reduced worse than the best alias | outside → inside | core-seconds, plain | reduced |
|---|---|---|---|---|---|---|
| 11 | 859 | 670 | **0** | 20 | 464 | 950 |
| 12 | 1262 | 1013 | **0** | 40 | 1516 | 5628 |

So the reduced walk loses nothing any alias had and places 60 placements the
plain walk called outside. The `45` and `504` slides are unchanged at both
lengths (`iooii`, `ioooii`; `iiooi`, `iioooi`), so F-042 stands. The ones that
move include `404` (`ioooi` → `iiiii` at 11, `iooooi` → `iiiiii` at 12),
`405`, `5004`, `36`, `6006` (`ooo` → `iii` at 12), and `4056` (`oio` →
`oii` at 12), the one shape H-020 had to amend its statement for.

**It costs more, and that is not a saving.** A reduced step tries every vertex
a two-arrow relation can be added at, so a row costs about twice as much, and
the outside orbits it has to close are the dearest part: 307 outside placements
took 4145 core-seconds at `n = 12`, against 1311 for 389 under the plain walk.
Walking plain first and reduced only where plain did not find a certificate
barely helps (5454 against 5628), because it is the outside orbits and not the
inside answers that cost. The factor went from 2.0 at 11 to 3.7 at 12;
nothing longer has been measured.

**The mirror is a second duplication.** The relation dual sends a row to a row
of the same class and the move set is closed under it (F-026), so the verdicts
of a row and its mirror should agree. Over the same runs: **300 of 300** mirror
pairs agree at `n = 11` under the plain walk, 288 of 288 under the reduced one,
398 of 398 and 384 of 384 at `n = 12`. Asking one of each pair removes 12 to 17
percent of a census (3034 → 2637 placements at `n = 16` under the plain walk,
2545 → 2159 under the reduced one).

**What changed in the code.** `batch.py cores` and `batch.py sample` take
`--walk plain|reduced`; the default is `plain`, so every command in
`OVERNIGHT.md` means what it meant, and `reduced` writes a ledger whose name
ends `-reduced`. Under `reduced` the catalogue drops every word holding a `2`.
Under both, the census asks only the first of each mirror pair in catalogue
order and `--summary` reads the other half of each slide in the mirror;
`--no-mirror` turns that off. The mirror is a filter, not an instrument, so
the ledger is the same one.

Reproduce: the comparison is `_verdictFor(n, word, offset, 20000, 6000, free =
...)` over `batch._placements` with `--walk plain` and `--walk reduced`, which
at `n = 12` is about 2 core-hours. `tests/test_reduced_walk.py` pins the `404`
case, the catalogue and the mirror.

---

## E-048 — The leftover rate at `n = 13` and `n = 17`, by one instrument
*2026-09-22* · **`n = 13` is 39.9% +- 0.7 with no cap in it; `n = 17` is somewhere between 47% and 70%** → H-019

Two depth-0 samples from `OVERNIGHT.md`'s first "tonight" line, run on the night
of 2026-09-20 alongside the censuses of E-046 and E-047. Both stopped on the
9-hour budget, which for a sample is a prefix and still uniform.

| n | drawn | core-h | s/draw | theorem | moves | **leftover, orbit closed** | leftover, orbit capped |
|---|---|---|---|---|---|---|---|
| 13 | 4575 | 18.0 | 14.1 | 13.5% | 46.6% | **39.9% +- 0.7** | **0** |
| 15 *(E-045, depth 4, old rows)* | 879 | 62.7 | 257 | 7.7% | 34.2% | **48.8% +- 1.7** | 9.2% |
| 17 | 214 | 9.0 | 152 | 3.7% | 26.6% | **47.2% +- 3.4** | 22.4% |

**`n = 13` is the first clean point above `n = 11`.** Every one of its 1825
leftovers had a forward orbit that *closed*, so the rate carries no cap slack at
all -- it is exactly "the moves do not reach an almost separate row", the same
statement as F-032's exhaustive 0.6, 5.4 and 16. The series by one definition is
now 0.7, 5.4, 16, 28 (60 draws), **39.9**.

**Above that the cap decides the answer.** The closed-orbit fraction, which is a
lower bound on the leftover rate, reads 48.8% at `n = 15` and 47.2% +- 3.4 at
`n = 17`: flat. The capped fraction, which could go either way, goes from 9% to
22%. So "still rising past 15" and "levelling off near a half" are both
consistent with what is on disk, and only a larger `--orbit-limit` separates
them. The `n = 15` row is E-045's, whose rows predate the closed/capped split;
its 81 capped leftovers were counted there from the orbit sizes.

**What it costs, which the menu had wrong.** `OVERNIGHT.md` said a depth-0 draw
is about a millisecond below `n = 13`. At `n = 13` it is **14 s**, and 17.5 of
the 18 core-hours went on leftovers -- closing an orbit is the whole cost, and
at `n = 13` that is most draws. At `n = 17` a draw is 152 s, and the 48 capped
ones took 4.7 of the 9 core-hours between them. One worker at `n = 17` is 214
draws a night; the `--count 20000` on the menu was two orders of magnitude past
what a night does, which is harmless (the budget cuts it) but should not be read
as a plan.

**By overlap, at `n = 13`**, the leftovers are 254 at overlap 2, 696 at 3, 509
at 4, 251 at 5 and 115 above. Overlap 2 -- F-042's cell `(2, 1)` and its
neighbours -- is one leftover in seven, as it should be if no bound on the overlap
cuts the leftovers off.

**A correction to E-044 found on the way.** Its table gives `n = 12` 208012
LNAs. That is Catalan(12), the count at `n = 13` (this run's summary prints it
for `n = 13`); `n = 12` has Catalan(11) = 58786. The rate there is unaffected,
since the draw is by index and the count is only printed.

Reproduce:

```bash
python batch.py sample 13 --count 50000 --summary
python batch.py sample 17 --count 20000 --summary
```

---

## E-047 — Two heavy clusters in one line, at lengths with room for them
*2026-09-22* · **outsiders with a free arrow between the clusters exist from `n = 14`; every one has a half that is outside on its own** → H-018, F-040

F-040 found no LNA outside a quipu class with two heavy clusters and a free arrow
between them, at every length up to 11, and noted the shape barely fits there.
Three runs from `OVERNIGHT.md` asked the same of the move closure at lengths
with room:

| run | placements | core-h | inside | outside | undecided | free-gap rows |
|---|---|---|---|---|---|---|
| `cores 15 --max-word 2 --pair-word 2 --gaps 1,2,3,4` | 1548 | 18.1 | 776 | 751 | 21 | 130 |
| `cores 17 --max-word 2 --pair-word 2 --gaps 1,2,3,4` | 2256 | 41.9 | 1017 | 1029 | 210 | 210 |
| `cores 16 --max-word 2 --pair-word 3 --gaps 1,2,3 --core-limit 900` | 859 | 17.9 | 391 | 401 | 67 | **0** |

The single-core censuses of E-046 hold pair words too (their default `--gaps
1,2,3`), and contribute 4, 10, 30 and 50 free-gap rows at `n = 11, 12, 14, 16`.

**The count F-040 made, at lengths it could not reach.** Over all 434 rows with
two heavy clusters and a free arrow between them: **388 inside, 32 outside, 14
undecided.** None at `n = 11` or 12 is outside. The first is at `n = 14`:
`330004500000`, a `33` against the source and a `45` five arrows in, whose
forward orbit closes at 1895 rows without an almost separate member.

**Every outsider is explained by one of its halves.** Looking each half up alone,
at the same offset in the same length:

| left half alone | right half alone | the pair | rows |
|---|---|---|---|
| inside | inside | inside | **364** |
| inside | inside | outside | **0** |
| inside | outside | outside | 32 |
| inside | outside | **inside** | **24** |
| inside | outside | undecided | 14 |

So with a free arrow between them, two placeable clusters make a placeable pair
every time (364 of 364), and each of the 32 outside pairs has a half that is
outside where it sits. The `45` in `330004500000` sits in its own outside band
(`45` at `n = 14` is `ioooooii`; it is at offset 5). What looked like the case
that would break the single-cluster reading is a single-cluster outsider with a
harmless neighbour.

**But the halves are not independent, and the 24 say so.** A `33`, `34` or `44`
at or near the source, three or four arrows before a `35` or `36`, carries the
pair inside where the `35` or `36` alone is outside: `3300035` at offsets 0 to 2
at `n = 17`, `33000035` at 0 and 1, and so on through `34` and `44`, at `n = 15,
16, 17`. The rescue reaches less far as the gap widens -- three offsets at gap 3,
two at gap 4 -- and every right half involved is one whose own slide has an
inside head (`35`: `ii…`, `36`: `i…`). One reading is that the left cluster,
pushed off the source, lets the right one reach its own head; nothing here
checks that.

**Without a free arrow the interaction goes the other way too.** Among the rows
where the two clusters touch through a one-arrow overlap, eight have both halves
inside alone and the pair outside -- all of them `35 0^g xx` at offset 1
(`3500033` at `n = 11`, `3500034` and `3500044` at 12, `3500036`, `3500046`,
`3500056`, `3500066` at 14, `3500035` at 15), where the `5` reaches over the gap
into the second cluster.

**The run that answered nothing, and why.** `--pair-word 3 --core-limit 900` at
`n = 16` has no free-gap row at all. The catalogue is sorted by word length, so
its first 900 words are the gap-1 pairs -- and **a gap of one or two never has a
free arrow** when every relation is two arrows or more: the last relation of the
first half reaches over it. Measured on the catalogue at `n = 16`:

| pair-word 2, gap | 1 | 2 | 3 | 4 | 5 | 6 |
|---|---|---|---|---|---|---|
| placements | 406 | 496 | 500 | 400 | 300 | 200 |
| with a free arrow | 0 | 0 | 50 | 120 | 180 | **200** |

and for `--pair-word 3`, 0 of 6135 at gap 1, 170 of 7520 at gap 2, and all 1447
at gap 6. The night's 859 placements at `--pair-word 3` are real rows about
touching clusters and are kept, but the free-gap question needs `--gaps 5,6`.

Reproduce:

```bash
python batch.py cores 15 --max-word 2 --pair-word 2 --gaps 1,2,3,4 --summary
python batch.py cores 17 --max-word 2 --pair-word 2 --gaps 1,2,3,4 --summary
python batch.py cores 16 --max-word 2 --pair-word 3 --gaps 1,2,3 --summary
```

The half-by-half table is not something `--summary` prints; it came from joining
each pair row to the single-core rows of the same length on `(core, offset)`.

---

## E-046 — The core census at lengths 11 to 17, and the six undecideds resolved
*2026-09-22* · **H-020 holds for every single cluster from `n = 13` to 17; the undecideds were all outside; the census walks the same orbits over and over** → H-020, F-051

Four `overnight.py` invocations between 2026-09-20 19:15 and 2026-09-21 23:17,
all from `OVERNIGHT.md`: the first "tonight" line, the "run of lengths", the
"two-cluster shapes" (E-047) and the "six undecideds, sharpened". The
`--max-word 4` ledgers now stand at:

| n | placements | cores | inside | outside | undecided | complete | core-h |
|---|---|---|---|---|---|---|---|
| 11 | 859 | 337 | 675 | 184 | 0 | yes | 0.3 |
| 12 | 1262 | 403 | 873 | 389 | 0 | yes | 0.7 |
| 13 | 367 | 62 | 287 | 80 | 0 | no (E-045) | -- |
| 14 | 2148 | 443 | 1252 | 896 | 0 | **yes** | 9.9 |
| 15 | 932 | 125 | 666 | 260 | 6 | no (E-045) | -- |
| 16 | 3034 | 443 | 1599 | 1278 | 157 | **yes** | 34.6 |
| 17 | 856 | 89 | 636 | 196 | 24 | `--core-limit 250` | 11.3 |

**H-020, asked properly.** Every core with one heavy cluster that is decided at
two lengths from 13 to 17 was compared between them: **975 comparisons over 283
cores, no failure** of "the longer slide is the shorter one with the interior
verdict repeated". The `45` core, F-042's example, reads `iooii`, `ioooii`, …,
`iooooooooii` from `n = 11` to 17 -- head 1, tail 2 at every length -- and its
opposite `504` is head 2, tail 1 at every length. At `n = 14` the 343
single-cluster cores split 118 inside everywhere, 97 outside everywhere, 127
inside at the ends and outside between, and **one** with a shape the head/tail
reading does not cover: `4056`, `oio` / `oooio` / `oooooio` at 12, 14, 16, which
is inside one offset from the sink and outside at the sink itself. Its suffix
`io` is as fixed as any tail; it is a word, not a count. No single-cluster slide
is inside in its interior and outside at an end.

**Below `n = 13` the law is not visible yet, as F-042 predicted.** Twelve
single-cluster cores change shape between 11 and 12 or 12 and 14 -- `44066`
`io` → `oooo`, `6600044` `oi` → `oooo`, `550066` `i` → `ooo` -- and every one of
them is a long word whose slide at the shorter length is three offsets or
fewer, where a placement is near both ends at once.

**Two-cluster cores do not obey it, and should not.** 31 incompatibilities
between lengths, all from pair words: `3500035` is `iio` at 14 and `ooooo` at 16,
because its right `35` moves away from the sink as the line grows while its left
one stays at the source. E-047 is what they obey instead.

**The six undecideds of E-045, at three times the orbit limit.** `--orbit-limit
60000 --join-limit 40000 --cores 245,2045,2245,2555,2556,3344` at `n = 15`, 43
placements, 2.3 core-hours: **all six are outside**, each a closed orbit of
**21709 rows** -- just past the 20000 the census had. The heads and tails E-045
read off are unchanged. And across the whole census, the 92 slides that hold an
undecided are every one consistent with the other lengths when `?` is read as
`o`, and two of them also when read as `i`; none only as `i`. The undecideds
are the largest outside orbits, which sit next to the inside end (F-051), and
they are almost certainly outside.

**Where the time went -- and it is the opposite of E-045.** The inside answers
are now nearly free: 1.8 of `n = 16`'s 34.6 core-hours. Outside took 12.5, and
**the 157 undecided took 20.3**, 7.8 minutes each, for placements every other
line of evidence says are outside. The cost table in `OVERNIGHT.md` estimated
8.7 core-hours for `n = 16`; the real figure is four times that, and it is the
cap that the estimate missed.

**The census walks the same orbits again and again.** Placements with the same
closed-orbit size are frequent -- at `n = 14`, the 896 outside placements have
**107** distinct orbit sizes between them, and one size, 7393, was walked 72
times for 3.7 core-hours. Walking a handful of them again and comparing the sets
(F-051): same size is same orbit, or a mirror pair of orbits. If each distinct
orbit were walked once, the outside rows would cost 0.5 core-hours instead of
9.2 at `n = 14`, 1.0 instead of 12.5 at `n = 16`, and 2.1 instead of 13.9 for
the `n = 17` pairs.

**A catalogue word is not a core.** `--core-limit 250` at `n = 17` gave 89
cores, not 250: the catalogue lists every word the digit ranges allow, and most
four-letter words are not LNAs at all (their relations' ends do not increase)
and have no placement at any length. The cut is still the same at every length,
which is what it is for, but it is a cut of the catalogue, not a count of cores.

Reproduce:

```bash
python batch.py cores 14 --max-word 4 --summary
python batch.py cores 16 --max-word 4 --summary
python batch.py cores 15 --max-word 4 --orbit-limit 60000 --join-limit 40000 --summary
```

The cross-length comparison is not in `--summary`: it reads every
`cores-n*-w4p2a6g123-o20000j6000.jsonl` ledger, builds each core's slide per
length, and checks that each pair of decided slides differs by a run of the
interior verdict.

---

## E-045 — The length-15 night: two censuses and a sample, all three cut off
*2026-09-20* · **no census finished; the instrument was the bottleneck, not the machine** → H-018, H-019, H-020

The night `overnight.py --hours 9 --only sample15 cores15 cores13` was left to
run. All three jobs used their whole budget and all three stopped on it, with
the work they had done on disk:

| job | units done | of | core-hours | what it was for |
|---|---|---|---|---|
| `cores15` | 932 | 2591 | 53.8 | H-018, the census at a length with room |
| `cores13` | 367 | 1705 | 18.0 | the control length F-042 already covered |
| `sample15` | 879 | 6000 | 62.7 | H-019, the leftover rate at `n = 15` |

The machine was not the problem: 134 core-hours came back from 15 workers in 9
hours, which is a saturated machine. **The instrument was.** Three things came
out of reading the ledgers, and the first is much the largest.

**1. The walk was paying for the whole orbit to answer a membership question.**
Of `cores15`'s 932 placements, the 666 that came back `inside` cost 49 of the
53.8 core-hours; the 260 `outside` ones cost 3.8. That is backwards -- `inside`
is the *easy* answer -- and the reason was that `_verdictFor` called
`freeMoves.orbitOf`, which enumerates to its 20000-row cap, and only then looked
through the result for an almost separate row. Re-running a random twelve of
those `inside` placements with the walk stopping at the first almost separate
row it meets: every one of them found its certificate within 351 rows, nine of
the twelve within 100, and the twelve together took **5.8 seconds against the
2818 seconds they cost on the night** -- 486x. `sampling.probe` had the same
shape and the same 15.5 core-hours of `moves` rows to show for it.

`freeMoves.orbitReport` is the fix, with a `stopWhen` predicate and, because a
walk that stops early must not be mistaken for one that closed, an explicit
`stoppedBy` of `closed`, `found` or `cap`. The verdicts are unchanged; what
changed is the price. Measured afterwards, single core, over a random sample of
each catalogue:

| census | placements | median | mean | one core |
|---|---|---|---|---|
| `cores 13 --max-word 4` | 1705 | 0.18s | 2.35s | **1.1 h** |
| `cores 15 --max-word 4` | 2591 | 0.28s | 5.27s | **3.8 h** |
| `cores 16 --max-word 4` | 3034 | 0.61s | 10.35s | **8.7 h** |
| `cores 17 --max-word 4` | 3477 | 2.66s | 38.82s | **37.5 h** |

`cores15` was four nights of work and is now half an hour on eight workers. The
catalogue grows slowly and the price of a placement does not: `n = 17` is still
a night, `n = 18` at this width is several.

**2. The two censuses walked their catalogues at different speeds, so only
their overlap could be read.** `cores13` reached 62 cores and `cores15` reached
125, both from the front of the same catalogue. A census read against another
length is the entire point of running one, and the budget, not the question,
decided where each stopped. `--core-limit` and `--cores` now cut the catalogue
deliberately instead, and neither is in the ledger's name, so two nights can
split one census between them.

**3. The shapes the length was chosen for got no units at all.** `--gaps` puts
two-cluster cores in the catalogue after every single core, and at the rate the
night ran neither length reached them: "rows with two heavy clusters and a free
arrow between them: 0" in both summaries. F-040's question -- the one that needs
`n >= 13` to be askable -- was not asked. It needs its own run, which
`--max-word 2 --pair-word 2` gives, and that is now in `OVERNIGHT.md`.

**What the partial data looks like, recorded and not concluded from.** Of the 62
cores done at both lengths, 25 have an `outside` somewhere in their slide. Every
one of those 25 has the same shape at both lengths: some number of inside
offsets at the source end, some number at the sink end, and outside everywhere
between, with **both counts identical at `n = 13` and `n = 15`** and the outside
middle absorbing the two extra offsets. Not one of the 25 has an inside in its
interior. H-020 is that observation written down as something to test; it rests
on two lengths, one of them a third finished, and is not a finding.

Two smaller things worth having on the record:

* **Six placements came back `undecided`, and five of the six sit exactly at the
  boundary** between the outside middle and the inside tail (`ooooo?ii`,
  `oooo?ii`, `ooooo?i`), the sixth at the head boundary (`ii?ooooo`). The hard
  cases are where the answer changes, which is where a sharper limit is worth
  spending on: `--cores 245,2045,2245,2555,2556,3344 --join-limit 40000`.
* **81 of the 510 sampled leftovers, one in six, had walks that hit the cap**
  rather than closing. `settledBy == 'leftover'` was covering both, so a
  leftover *rate* at `n = 15` is part rate and part budget. `probe` now records
  `orbitClosed` and the summary splits them, and `--orbit-limit` has joined the
  sampler's ledger name, which it should always have been in -- the same
  mistake `--pair-word` made in `cores` before the first night.

Reproduce, or continue:

```bash
python batch.py cores 15 --max-word 4 --summary
python batch.py cores 13 --max-word 4 --summary
python batch.py sample 15 --count 6000 --depth 4 --summary
```

The ledgers from the night are kept and the new runs resume from them. Their
rows carry no `stopped` or `orbitClosed` field, which is how a row written
before the walk learned to stop early can be told from one written after. The
sample ledger was renamed from `sample-n15-s0-d4.jsonl` to
`sample-n15-s0-d4-o20000.jsonl`, because `--orbit-limit` was missing from the
name and two runs under different limits disagree about what a leftover is.

`OVERNIGHT.md` is the menu this run produced: what each parameter changes, what
a census of each length costs, and the runs worth making next.

---

## E-044 — The sampler, calibrated against the lengths whose answer is known
*2026-09-19* · **agrees at `n = 9`, 10 and 11; `n = 12` is 28% leftover** → H-019

`batch.py sample` is only worth running at `n = 16` if it gives the right answer
at `n = 10`, where the answer is known exhaustively. This is that check. The
draw is uniform over all Catalan(n - 1) LNAs of the length; each is put through
the cheap pipeline one row at a time (`sampling.probe`), where F-032 measured the
same thing a length at a time.

| n | LNAs | drawn | theorem | moves | **leftover** | exhaustive leftover |
|---|---|---|---|---|---|---|
| 9 | 1430 | 60 | 40% | 58% | **1.7% +- 1.7** | **0.70%** (F-032: 0.6%) |
| 10 | 4862 | 400 | 31.2% | 64.0% | **4.8% +- 1.1** | **5.4%** (F-032) |
| 11 | 16796 | 6 | 33% | 50% | 17% +- 15 | 16% (F-032) |
| 12 | 208012 *(sic: 58786 -- E-048)* | 60 | 27% | 45% | **28% +- 5.8** | not known |

**`n = 10` is the load-bearing row**: 400 draws put the leftover rate at
4.8% +- 1.1, and the exhaustive answer is 5.4%. `n = 11` drew only 6 before the
run's time limit — the orbit walk is much slower there — so its agreement is
suggestive and no more.

**The exhaustive `n = 9` pass was run here too**, over all 1430 rows, as a check
that `probe` asked one row at a time agrees with `overlaps.py` asked a length at
a time: 610 by the theorem, 810 by the moves, **10 leftovers, 0.70%**. It does.

**`n = 12` is the new number.** 28% +- 5.8, against 0.7% at `n = 9` — the rate
is rising steeply and the sampler is the only way to see it above `n = 11`.
Preliminary: 60 draws, one seed. H-019 is the hypothesis this feeds and says
what would settle it.

**A leftover rate from a sample is an upper bound, not an estimate of the
truth.** `freeMoves.orbitOf` walks forwards only and stops at `--orbit-limit`,
so a row it fails to place may still be placeable — by a longer walk, or by a
walk from the other direction, which is the asymmetry E-037 recorded. The rates
above are therefore "not placed by this much walking", and the exhaustive
figures they are checked against carry the same caveat.

**The run that was cut off resumed correctly**, which was not the point of the
experiment but is worth recording: `n = 11` stopped at 6 of 400 draws on a time
limit, and the ledger holds those 6, so the same command continues from draw 7.

Reproduce:

```bash
python batch.py sample 10 --count 400 --jobs 4
python batch.py sample 10 --summary
```

---

## E-043 — The deduplicated walk, checked against the plain walk
*2026-09-19* · **same answers everywhere it was checked; 2.2x to 6.1x faster** → F-049, F-050

The dedup of E-042 is only worth having if it changes no answer. Checked by
running both walks over **every LNA of a length** and comparing three things at
once: the set of lines collected, the set of hereditary forms collected, and the
set of canonical keys the visitor was shown.

| length | depth | LNAs | mismatches | nodes plain | nodes deduped | ratio |
|---|---|---|---|---|---|---|
| 5 | 4 | 14 | **0** | 847 | 674 | 1.3x |
| 6 | 5 | 42 | **0** | 14701 | 7427 | 2.0x |
| 7 | 5 | 132 | **0** | 94498 | 39280 | 2.4x |
| 8 | 4 | 429 | **0** | 143068 | 78295 | 1.8x |

**It failed first, and the failure was real.** Before the sign gauge was
quotiented out, `n = 7`, `30300`, depth 5 lost one node: the walk reached one
algebra under two presentations differing only in the sign of a zero relation,
which are the same ideal, so the dedup was right to identify them — and the
*procedure* then gave two different answers from them. That is F-050, and it was
found by this check rather than by reading.

**Wall clock, on the searches the merge hunt runs** (`n = 9`, one container, one
process):

| start | depth | plain | deduped | speedup |
|---|---|---|---|---|
| `3345000` | 4 | 8.0 s | 3.6 s | 2.2x |
| `3345000` | 5 | 38.4 s | 10.7 s | 3.6x |
| `3345000` | 6 | 184.9 s | 30.5 s | **6.1x** |
| `3033030` | 4 | 4.9 s | 2.4 s | 2.1x |
| `3033030` | 5 | 18.4 s | 5.9 s | 3.1x |
| `3033030` | 6 | 77.1 s | 15.2 s | **5.1x** |

The speedup is below the node ratio because the key costs something at every
node; it grows with depth for the same reason the node ratio does.

**What the dedup does not preserve is the number of *visits*.** At `n = 9`,
`3345000`, depth 6 the plain walk collects 54 line records and the deduped walk
13 — and the **set** of LNAs reached is identical, 4 either way, at depths 4 and
5 as well. Every consumer in the repo builds a set, so this is invisible to all
of them; a caller that counted records would be counting routes, which was never
a meaningful number.

**And end to end, through `merges.py` itself.** The same run at `n = 9`, depth 4,
`--all-groups`, once with the dedup and once with `--no-dedupe`: all 9 members
searched, **every `lnasReached`, `reachedOrbits`, `coveredOrbits` and `alarms`
identical**, 121.5 s against 215.1 s of search time — 1.8x. That is the shallow
end; the depths the overnight job runs at are 5 to 8, where the single-search
measurement above is 3.6x to 6.1x.

`merges.py` now passes a `fingerprint.Visited` by default and records what it
skipped in the checkpoint's `walk` field, so a run's cost can be read back
rather than re-measured. `--no-dedupe` restores the old walk, for measuring what
the dedup changes rather than for producing answers.

Reproduce: `tests/test_fingerprint.py::test_dedup_reaches_exactly_what_the_plain_walk_reaches`
pins the n = 5 to 7 cases at the depths above.

```bash
python merges.py 9 --depths 4 --all-groups --checkpoint logs/a.jsonl
python merges.py 9 --depths 4 --all-groups --no-dedupe --checkpoint logs/b.jsonl
```

---

## E-042 — How much of a mutation search is repeated work
*2026-09-19* · **3.6x at depth 4, 6.3x at 5, 11.4x at 6, and compounding** → F-049

`mutationSearchDepthFirst` walks mutation *sequences* and has never deduplicated
the algebras they reach. This counts what that costs, over the two leftover
orbits at `n = 9` that `merges.py` searches from, by keying every node the
visitor is shown with `search.quiverKey`.

| start | depth | nodes | distinct | ratio | parallel-arrow nodes |
|---|---|---|---|---|---|
| `3345000` | 4 | 779 | 216 | 3.6x | 0 |
| `3345000` | 5 | 3887 | 615 | 6.3x | 0 |
| `3345000` | 6 | 19483 | 1708 | **11.4x** | 40 (0.2%) |
| `3033030` | 4 | 350 | 108 | 3.2x | 4 (1.1%) |
| `3033030` | 5 | 1435 | 262 | 5.5x | 44 (3.1%) |
| `3033030` | 6 | 6088 | 639 | **9.5x** | 284 (4.7%) |

**The ratio roughly doubles per level**, which is the number that matters: the
waste is not a constant overhead to be shrugged at but the dominant term at the
depths the merge hunt wants. Extrapolating the two columns, depth 8 is 30x to
40x, and depth 8 at `n = 10` is exactly what `overnight.py` is running.

**Why there are so many routes.** A mutation is invertible and mutations at
distant vertices commute, so the number of sequences reaching a given algebra
grows with the depth faster than the number of algebras does. Nothing about
this is specific to these two starts.

**The parallel-arrow census, which decides whether a canonical form is hard.**
Over the two depth-5 walks, 44 of 5322 nodes have parallel arrows, and **every
one of them has exactly one bundle of exactly two arrows**. So the arrow-key
ambiguity that NOTES.md has recorded as an open want since F-039 costs a
minimisation over 2 relabelings, not a search. There was no node with two
bundles, and none with a bundle of three.

**Vertex labels do not move under mutation**, so none of this is graph
isomorphism testing: two algebras reached from one start are equal on the nose
or not at all. That is why the key is exact and cheap, and why the probabilistic
fingerprint this measurement was meant to justify turned out not to be needed
for identification at all — only, in `fingerprint.digest`, for storing a very
large visited set in less memory.

Reproduce:

```python
from quivermutation import nakayama as nk, search, fingerprint
alg = nk.LinearNakayamaAlgebra(9, [3, 5, 0, 5, 0, 0, 0])
visited = fingerprint.Visited()
search.mutationSearchDepthFirst(alg, 6, [], 'x', printOutput = False)   # plain
print(visited.summarise())
```

---

## E-041 — The two separators of the sweep, checked
*2026-09-19* · **both hold; one reproduces the quipu boundary exactly, the other certifies 619 rows at `n = 11`** → F-047, F-048

E-040 ended by naming two criteria as its highest-value unverified output, and
warning that a criterion quoted out of a paper should be assumed to be missing a
hypothesis until it has been run against a known answer. This is that run.

### (a) The `Z`-congruence invariant (math/0610685 Cor. 3.15) → F-047

Profile: the Smith normal form of `g(Φ)` for each irreducible factor `g` of the
Coxeter polynomial.

* **Soundness, on every member of every orbit** rather than a sample: 1430 LNAs in
  48 orbits at `n = 9`, 4862 in 113 at `n = 10`. **Zero orbits split.**
* **Sharpness:** splits 1 of the 11 cospectral orbit-groups at `n = 9`, 3 of 25 at
  `n = 10`.
* **The `n = 9` split was then named by the quipu theorem**, which is the check
  that turns a refinement into a separation: all four orbits on one profile are
  `P^(1,4)_(1,0,1)`, both on the other are `P^(1,2)_(1,1,2)`, no orbit on the
  wrong side. The invariant reproduces the true class boundary on the exact pair
  the Coxeter polynomial cannot see.

Cost: about three minutes for `n = 9`, fifteen for `n = 10`, in sympy. The Smith
normal form is the expensive part and it is per irreducible factor, so this scales
with the factorisation rather than with `n`.

### (b) The periodicity criterion (math/0611201 Thm. 3.4) → F-048

`Φ` periodic and the Euler form indefinite certifies not piecewise hereditary.

* Fires on **0** LNAs at `n = 5` to `9`, **3** at `n = 10`, **638** at `n = 11`.
* At `n = 10` the three are `34504030`, `50505000`, `45050400` and
  `piecewiseHereditary` certifies **none** of them — the rows backlog 20 wants
  `lemma:taupathimpliesnotpwh` for. At `n = 11`, 619 of the 638 are new.
* **Falsification test:** an almost separate LNA is piecewise hereditary by the
  quipu theorem, so the criterion must never fire on one. Over 30648 rows at
  `n = 5` to `11` it fires on 641, **not one almost separate**.

This is the criterion E-040's warning was about, in its usable form. The version
that misfired there was de la Peña's, which needs "not of Dynkin module type"
supplied separately; Ladkani's asks for an indefinite Euler form instead, and
indefiniteness rules the Dynkin and Euclidean cases out by itself. **The same
mathematics, and one statement of it is safe to implement while the other is
not** — which is the concrete lesson, rather than the general caution.

### What is still not done

Both are verified as *criteria*; neither is in the code. F-047's profile has been
checked at two lengths and F-048's at seven, so porting them is now a matter of
writing them into `invariants` and `piecewiseHereditary` rather than of deciding
whether they are true. Backlog 32 is updated.

---

## E-040 — A literature sweep aimed at merging classes of LNAs
*2026-09-19* · **21 summaries; one criterion that classifies the tame half outright, and three merges at `n = 11` no move of ours makes** → F-043, F-044, F-045, F-046

The question put to the literature was narrow on purpose: **what merges two
LNAs?** Not what classifies Nakayama algebras, not what invariants exist — what
would let two of our orbits be joined, or be proved distinct. Anything that could
not be tied to that in a sentence was rejected.

### How it was searched

Three passes, and the third is the one that paid.

1. **Backwards**, through the reference lists of the three papers the project
   already uses (arXiv:2112.08129, 2305.06642, 2310.08346). Seventeen distinct
   references between them — a small enough set to read in full. This is what the
   `literature/README.md` candidate list was built from.
2. **Outwards**, from those into the authors' own corpora: Ladkani's 27 arXiv
   papers, the Happel school, the silting-mutation line.
3. **Forwards**, by citation. Semantic Scholar's graph API on the three papers'
   arXiv ids, plus `export.arxiv.org` title and abstract search on "Nakayama" ×
   "derived equivalence". **This found the two best papers in the sweep, and no
   backward reference list could have**: arXiv:2302.02880 (Ueda) and
   arXiv:2203.15735 (Dong–Lin–Ruan) are both later than everything we cite, and
   Brüstle came in as a reference of arXiv:1910.01494, which itself was only found
   forwards. *Do the forward pass first next time.*

Roughly 60 papers screened on abstracts, 21 read closely enough for a file, 22 of
Ladkani's rejected with a recorded one-line reason each so they are not re-screened.

### What came back, sorted by what it does

**Merges.** `research/literature/` now holds four sources that produce derived
equivalences between LNAs: Ueda's Cor. 1.3 (F-043), the Happel–Seidel symmetry and
its extension in Lenzing–Meltzer–Ruan Prop. 4.1, Dong–Lin–Ruan Prop. 4.5, and
Ladkani's `A(mn, m+1) ≃ kA_m ⊗ kA_n` (0911.5137 Cor. 1.2). Every one of them is
about **radical powers** `kA_n/rad^r` or a tensor of two lines — the thinnest
family of rows we have. Nothing found speaks about an LNA with relations of
several different lengths, which is the open case.

**A classification.** Brüstle's Theorem 1.2, which decides the derived class of
any LNA with non-negative Euler form from three numbers: F-045.

**Separators.** Ladkani's Cartan-matrix-up-to-`Z`-congruence (math/0610685
Cor. 3.13), reported to split cospectral quipu groups the Coxeter polynomial
cannot; and two periodicity criteria (math/0611201 Thm. 3.4; de la Peña,
arXiv:1310.1557) certifying non-piecewise-heredity, one of which is reported to
certify `34504030`, `50505000` and `45050400` at `n = 10`, which our own criteria
miss. **Neither has been re-verified here** — they are the obvious next thing to
check.

**Two lines closed.** `HH*(A) = k` for every LNA (arXiv:2312.14699), so idea 22
is dead; and no extension of the Avella-Alaminos–Geiß invariant to string algebras
exists, so R-008's line stays closed — arXiv:1910.01494's skewed-gentle conclusion
does not reach us, because its hypothesis is "no simple projective module" and
every LNA has one (`P_n = S_n`, from the sink).

### What was checked against the code, and what it cost

Everything below was run here rather than taken on trust, which is the only reason
the findings above are findings.

| check | result |
|---|---|
| Ueda Cor. 1.3, 15 instances at `n ≤ 16`, against `movesJoin` | all 15 joined — but by the **double mutation**, not the rule table (F-043) |
| Happel–Seidel Table 1, 11 star types, against `treeCoxeterKey` | 11/11, and an invented 12th row correctly fails (F-044) |
| Happel–Seidel Table 1, 12 sheaf types, against `canonicalWeightType` | 12/12 (F-044) |
| Brüstle Thm. 1.2, reimplemented, at `n = 9, 10, 11` | reproduces F-011's tame partition; 1 new merge per length; 0 contradictions (F-045) |
| LMR Prop. 4.1, 21 instances, against `movesJoin` | 15 joined, 6 not — all six with both orbits **exhausted**, not capped, at `n = 11, 13, 15` (F-046) |
| the three `n = 11` merges, against `derivedOrbits(11)` | four of our orbits merge into two (F-046) |
| de la Peña's periodicity criterion, naive reading, at `n = 9` | **certifies 273 LNAs including `A_9` itself** — the Dynkin exclusion is the whole criterion, caveat recorded in the file |

That last row is the one to remember: a criterion quoted out of a proof, applied
without its exclusions, certified the hereditary line as non-piecewise-hereditary.
Every summary in this sweep that states an implementable criterion should be
assumed to be missing a hypothesis until it has been run against something whose
answer we already know.

### What was not done

* The two separators above are unverified here (Ladkani's congruence invariant and
  the two periodicity criteria). They are the highest-value follow-up, because a
  separator is what F-010 has wanted since R-008.
* `n = 12` and up for Brüstle: the Smith normal form is cheap but `derivedOrbits`
  is not, so there is nothing to compare against past `n = 11`.
* Three papers are summarised **from secondary sources** — Happel–Seidel, Rickard,
  Assem–Happel — because they are journal-only and pre-arXiv. Happel–Seidel's has
  been checked (F-044); the other two have not.
* The cellular-automaton sweep of `literature/README.md` (H-009) was not touched;
  this sweep was about merging, not about the move rules as a rewriting system.

---

## E-039 — Ueda's radical-power equivalence, checked against the move table
*2026-09-19* · **15 instances at `n <= 16`, all 15 joined by the moves alone** → F-043

Prompted by the literature sweep: arXiv:2302.02880 Corollary 1.3 gives a triangle
equivalence `per N(n, l+1) -> per N(n, l)` for `n = p(p+1)q + p(p-1)r`,
`l = (p+1)q + pr`. Enumerating `p` in 2..5, `q` in 1..4, `r` in 0..4 plus the
half-integer case `p = 2`, and keeping `4 <= n <= 16`, gives 15 distinct `(n, l)`.

For each: build both LNAs, compare `coxeterKey`, and ask `freeMoves.movesJoin`
whether the moves join them, with the meeting row then checked reachable from
**both** ends by `orbitOf(..., target = meet)` -- a `movesJoin` result alone is
one walk from each side and worth confirming when the conclusion is that a paper
adds nothing.

* Coxeter keys agree in all 15, as they must.
* All 15 joined with `free = True` (derived equivalence, the same relation Ueda
  proves).
* All 15 joined again with **`free = False`**, so they are joined by *mutation*
  moves alone -- a stronger statement than the paper's, for these instances.
* Both-ends check passed in all 15.

Cost: under a minute for the whole sweep, `limit = 20000` rows per walk, never
approached.

**What was not done.** `n > 16` was not tried: the parameter grid thins out fast
(the next instances are at `n = 18` and `n = 20`) and the orbits grow, and the
point was made. The *other* corollary of the paper -- an equivalence from every
`N(n,l)` to an algebra of global dimension at most 2 -- was not checked, because
the target is not an LNA and the pipeline has nothing to compare it against.

Reproduce: `ueda2.py` in the merge session's scratchpad.

---

## E-038 — The branch's free-move table, re-measured under the guarded search
*2026-09-19* · **both rows reproduce exactly, and the merge changes no number** → E-037, F-041

E-037 was measured on `claude/quiver-nakayama-investigation` before F-038 and
F-039 landed on `main`, so it was measured with a search that took steps which
are not derived equivalences and with a Cartan matrix that counted a parallel
pair of arrows as one path. Merging the branch puts its measurements on top of
three changes at once:

* `search.mutationSearchDepthFirst` now refuses a step whose Coxeter key moves
  (`coxeterGuard`, on by default), so the walk is strictly shorter-reaching;
* `invariants.integerCartanMatrix` counts **arrow** paths and takes the rank of
  the ideal where the cheap count is not provably right, so the guard is reading
  a different number than it would have;
* `search.quiverKey` returns `None` at a quiver with parallel arrows, so those
  nodes are no longer meeting points (below).

Any of the three could have moved the table. Re-run of E-037 section 2, same
depth, `alsoDual = True`:

| | `n = 8` | `n = 9` |
|---|---|---|
| single deletions | 572 | 2002 |
| joined by the known moves | 562 | 1937 |
| joined by meeting at depth 3 | 10 | 52 |
| left | **0** | **13** |

**Identical to E-037 in every cell**, and the 13 left at `n = 9` are the same 13
pairs: `2302230/2300230`, `2302300/2300300`, `2302330/2300330`,
`2302302/2300302`, `2302030/2300030`, `2303020/2303000`, `3302302/3300302`,
`3022302/3020302`, `3002302/3000302`, `0230300/0030300`, `0230302/0030302`,
`0302302/0300302`, `0303020/0303000`. So F-041 stands as written: the guard
removed nothing the branch had counted, which is the same answer F-039 got for
the sweeps it re-ran — at these lengths the unguarded search was not reaching
anything the guarded one cannot.

`n = 10` was **not** re-run: 36s at `n = 8` and 296s at `n = 9` extrapolates past
what this was worth, and the two rows that were re-run are the two the finding's
claim rests on. The `n = 10` row of E-037 is therefore still a pre-guard
measurement and is marked as such there.

**One soundness fix the merge did need.** `quiverKey` keyed a node on
`pathAlg.rels`, and F-039 established that `rels` is a *lossy projection* once a
quiver has parallel arrows -- a path named by its vertices no longer says which
of two arrows it runs along, so two different algebras write down the same
`rels`. Before the merge this could not bite, because `procedure.isMutable`
refused to mutate a quiver with a parallel pair at all and the search never
descended past one. R-013 removed that refusal. Two searches could then have
"met" at a key that is not an algebra, which would be a fabricated proof of
derived equivalence -- the precise failure F-038 is about, reintroduced by a
different door. `arrowRels` cannot serve as the key either: the procedure hands
out arrow keys in the order it builds them, so the same algebra reached by two
routes carries different ones and there is no canonical form to compare across
routes (F-039 says this in as many words). So a parallel-arrow node is now not a
meeting point in either direction; the search still walks through it. No meeting
recorded at `n = 8` or `n = 9` was at such a node, which is why the table above
did not move.

Reproduce: the script is `reverify.py` in the merge session's scratchpad, and
the two rows it prints are `tests/test_other_families.py`'s
`test_every_single_two_arrow_deletion_at_length_eight_is_a_mutation` generalised
to a second length. Full suite after the merge: **3015 passed, 1 xfailed**.

---

## E-037 — What the short quivers can show, and two questions asked properly
*2026-09-17* · **the evidence base is narrower than it looks; the free move settles at `n = 8`; the barricade does not hold and bounded overlap is not the pattern** → F-040, F-041, F-042, H-017

*Renumbered at merge from `E-032`, which was taken on `main` first by an unrelated entry while this branch was open. Session logs and commit messages from the branch use the old identifier.*

Prompted from outside the code, and the prompt was the useful part: everything
known about the classes the quipu theorem misses comes from lengths 9 to 11,
where an LNA has very little room -- at `n = 11` no vertex is more than five from
an end -- so patterns found there may be patterns of the small cases rather than
of the problem.

### 1. How narrow the evidence is (F-040)

Counting heavy clusters -- runs of relations linked by overlaps of two arrows or
more, which is what puts an LNA outside the theorem:

| | `n = 9` | `n = 10` | `n = 11` |
|---|---|---|---|
| LNAs outside a quipu class | 9 | 262 | 2647 |
| of those, with two heavy clusters | 0 | 2 | 42 |
| with two clusters and a **free arrow between them** | **0** | **0** | **0** |
| with the cluster touching an end | 8 | 221 | 2119 |

So every unclassifiable LNA at every length worked on here is **one overlapping
cluster, usually against an end**. Two clusters with a free arrow between them
first fit at `n = 10`, and every LNA that has them is in a quipu class. The
*barricade* -- two clusters walling in a two-arrow relation -- needs 12 arrows and
first fits at `n = 13`.

### 2. The free move, asked one relation at a time (F-041)

*Measured before the Coxeter guard of F-038 existed. Re-run after the merge at
`n = 8` and `n = 9`, both rows identical; the `n = 10` row below has not been
re-measured. E-038.*

H-012 asks whether deleting a two-arrow relation is a mutation equivalence. Two
changes to how it is asked:

* **one deletion at a time.** The whole strip is a composition of single
  deletions, and each of those is a much shorter journey.
* **meeting in the middle.** `search.meetingPoints`: two searches that reach the
  same quiver have joined their algebras, at twice the depth for the same cost.
  Nothing in the pipeline did this -- `resolveMergeCandidates` keeps only the
  lines a search lands on and throws the rest of the tree away.

| | `n = 8` | `n = 9` | `n = 10` |
|---|---|---|---|
| single deletions | 572 | 2002 | 7072 |
| joined by the known moves | 562 | 1937 | 6768 |
| joined by meeting at depth 3 | 10 | 52 | 206 |
| left | **0** | 13 | 98 |

`n = 8` is settled outright. Of the 13 left at `n = 9`, eleven have both sides
almost separate with the same quipu, so the theorem already calls them one
derived class; only `2302330 / 2300330` and `3302302 / 3300302` are outside
everything, and they do not meet at depth 4 either. A depth-4 pass over the 98
left at `n = 10` joins none of them, at 1060s: depth 4 buys nothing over depth 3
here, on either length, which says the remaining pairs are either much further
apart than 4 + 4 mutations or not joined at all.

### 3. The barricade, built on purpose

The shape H-012's doubts are about, built at the lengths where it first fits: a
heavy cluster, a free arrow, a two-arrow relation, a free arrow, another heavy
cluster. `freeMoves.orbitOf` walks the moves out of one row, which is what makes
a length-13-to-16 question affordable at all -- `derivedOrbits` would partition
208012 rows to answer it about one.

**The moves get it out, in all 95 shapes tried.** Every pairing of six heavy
clusters on the left and right, at gaps of one to three arrows on each side and
lengths 13 to 16: `33000200330` at `n = 13` reaches its strip in an orbit of a
thousand rows, and so does every wider version. **The barricade does not trap a
two-arrow relation.**

**Two false starts, and both were the measurement rather than the mathematics.**

* Run first with the rule table left out -- F-032 having found that the double
  mutation subsumes it at `n <= 10` -- the same barricades came out **not**
  joined, with orbits of 53 to 89 rows against 1073 with the table. The table is
  not subsumed at these lengths.
* With the table in, 49 of the 95 still came out not joined -- and every one of
  them had an orbit of *exactly the 20000-row cap*, so what was measured was the
  budget. Walking from both ends instead (`freeMoves.movesJoin`, the move-level
  twin of `search.meetingPoints`) joins **all 49 in 45 seconds**, most of them
  instantly. A one-way walk that runs out of budget says nothing whatever, and
  the orbit size is the tell: if it equals the cap, there is no result.

So the shape H-012's doubts are about does not hold the relation in, at the
lengths where it first exists. What is untested is the user's fuller version --
four clusters at `n = 30` to `50` -- and the shapes here are the minimal ones.

### 4. Bounded overlap is not the pattern (F-042)

The generalisation asked for was a weaker version of "almost separate": overlaps
of at most two, or at most so many overlaps above one. Crossing those coordinates
against membership of a quipu class kills both. The cell `(max overlap 2, exactly
one of them)` -- the smallest possible step past the theorem -- already holds
outsiders at `n = 9` (`3033030`), `n = 10` (12 of them) and `n = 11` (84).

Chasing what those outsiders have in common instead: the ones with the most free
arrows are the same two little cores at every length, `45` and `504`, and sliding
`45` along the quiver gives a clean law -- inside when it touches the source or
comes within one arrow of the sink, outside everywhere in between, with the band
growing by one place per vertex. `0450000` at `n = 9` is inside, `04500000` at
`n = 10` is not. The condition that decides it is **where the cluster sits**, and
no condition on the relations by themselves can see the difference. F-042.

### 5. What the quipu members look like (H-017)

Walking every LNA outside a quipu class at `n = 9` to depth 5 and grouping the
quipu algebras reached by (cords, relations): the pairs that occur are (1,2)
(1,3) (1,4) (1,5) (2,3) (2,4) (2,5) (2,6) (3,4) (3,5), and **never one with
relations at most cords**. Reading `relations - cords` as a defect, a quipu class
is defect `<= 0` and these are all `>= 1`; the minimum over a class is 2 for
`3033030` and 1 for the eight-member class. That is the beginning of a normal
form, and it makes a sharp prediction about the polynomial-only candidates of
F-034 that sit below the diagonal. H-017.

---

## E-036 — What conditional deeper probing costs, and what it reaches at n = 9
*2026-09-18* · **the parallel-arrow region is reached by exactly one of the nine leftover members at n = 9; giving its branches two more mutations costs 2-4% of the run, and nine mutations into the region it still reaches nothing but its own dual** → H-016

A depth-bounded search gives every branch the same budget. `search.DeeperWhen`
gives extra mutations to the branches that reach a quiver meeting a condition,
with a per-branch budget so the walk still terminates; `merges.py --deeper-on`
asks for it from a command line. This measures the two things that decide
whether it is worth using: what it costs, and whether the extra depth it buys
reaches anything.

### 1. Cost and gain at n = 9

Every member of every leftover orbit at `n = 9` (9 members: the eight of
`3345000` and `3033030`), searched from itself and from its relation dual, plain
against `parallel-arrows:2` — two extra mutations for a branch that reaches a
quiver with a parallel pair, once per branch. Four cores; the seconds are the
sum over the nine members, not wall clock.

| depth | firings | grants | LNAs gained | LNAs lost | plain | probed |
|---|---|---|---|---|---|---|
| 4 | 58 | 4 | 0 | 0 | 89s | 91s |
| 5 | 600 | 32 | 0 | 0 | 418s | 435s |

**Every firing is `3033030`.** The other eight members never reach a quiver with
parallel arrows at all at these depths, so the probe is free for them and the
whole cost is one member's: 19s to 36s at depth 5, where raising the depth for
everyone from 5 to 7 would cost about twenty-five times the run. That ratio is
the case for the mechanism, and it is the one thing here that is not about
parallel arrows in particular.

**Nothing is gained, to depth 5.** The same LNAs are reached either way. This is
a weaker negative than E-035's: `3033030` is alone in its orbit *and* alone in
its Coxeter polynomial group, so the only outcome that would show here is it
reaching a **seeded** LNA — a leftover turning out to be in a quipu class after
all — and at depth 5 it reaches one LNA, its own dual.

### 2. One pass against two

Whether granting depth inside one search differs from recording the interesting
quivers and searching from those afterwards. The second contains the first, and
the containment can only be strict for a branch that leaves the region and comes
back, since a firing *below* the one that bought the depth is already inside the
subtree the grant paid for, at exactly the remaining depth a re-search would
give it.

| start | depth | extra | plain | one pass | two passes |
|---|---|---|---|---|---|
| `3030` | 4 | 3 | 50 | 105 | 105 |
| `3030` | 5 | 2 | 118 | 195 | 195 |
| `30330` | 4 | 2 | 67 | 86 | 86 |
| `30330` | 5 | 2 | 158 | 237 | 237 |

Nodes reached, counted by the quiver with its arrow names and its relations.
**Equal in every case**: no branch at these sizes leaves the region and returns
within the depth searched. So the one-go run is not the weaker of the two in
practice, which is the practical answer — the two-pass route's advantage is that
the count of firings is visible before the second round is paid for, not that it
reaches more.

### 3. The one member that reaches the region, pushed to depth 9 inside it

`3033030` is the only member of either leftover orbit whose walk ever reaches a
quiver with parallel arrows, so it is the whole of the `n = 9` test and it is
cheap. From it and its relation dual, plain against `parallel-arrows:2`:

| depth | firings | grants | deepest firing | reaches | seconds |
|---|---|---|---|---|---|
| 6 | — | — | — | itself | 98s |
| 6 + 2 | 4322 | 154 | 8 | itself | 221s |
| 7 | — | — | — | itself | 350s |
| 7 + 2 | 29122 | 826 | 9 | itself | 1200s |

The four ran together on four cores and the last two shared the machine with a
test run, so the seconds are an upper bound and the ratio between them is the
part worth reading.

"Deepest firing" is the length of the longest mutation path at which the
condition still held, so the last row walked **nine** mutations into the region.
It reaches nothing but its own relation dual, which is what depth 5 already
reached.

This is the `n = 9` half of what H-016 asks for, and past the depth it asks for.
It does not settle H-016: `3033030` is alone in its Coxeter polynomial group, so
the only thing it *could* show is a leftover turning out to be in a quipu class,
and one member at one length is not the hypothesis. `n = 10` and `n = 11`, where
H-013's leftover orbits sit, have not been looked at this way. But it is a
negative at a depth and a length E-035 could not reach, and it cost 20 minutes
on one core rather than the run over every member that a uniform depth 9 would
have been.

### 4. Over a whole classification

`classify.py --deeper-on` gives one probe to all three searching steps. At
`n = 8`, the shortest length whose classification needs a search at all:

| | classes | rows | firings | grants | seconds |
|---|---|---|---|---|---|
| plain | 11 | 429 | — | — | 38s |
| `parallel-arrows:2` | 11 | 429 | 44 | 4 | 39s |

**The answer does not move**, which is the check that matters: extra depth may
place a row the depth could not reach, and may never place one differently. The
published table of arXiv:2305.06642 is what both are checked against, as
`tests/test_classify_end_to_end.py` does. The condition does fire here, four
times buying depth, so this is the probe running over a real classification
rather than a no-op.

### Reproducing

Section 4 is `classify.py 8 --quiet` with and without
`--deeper-on parallel-arrows:2`.

Section 1 is `merges.py 9 --depths 4 5 --all-groups` run twice, once with
`--deeper-on parallel-arrows:2` and once without, comparing `lnasReached` and
`deeperFirings` per checkpoint record. The two runs can share one checkpoint
file: it records the condition, and a plain record does not count as covering a
probed search or the other way round.

Section 2 is the computation of
`tests/test_deeper_probing.py::test_recording_and_searching_again_contains_deepening_in_one_pass`
at the four settings in the table.

Section 3 is `merges.searchFrom((9, (3, 0, 3, 3, 0, 3, 0), depth, spec))` for
each row.

---

## E-035 — Lifting the parallel-arrow restriction, and re-measuring E-033
*2026-09-18* · **every wrong-key node at n = 6 and n = 7 to depth 5 was a mis-count; the new region reaches nothing new at these sizes** → F-039, R-013, H-016

E-033 walked the search tree with the Coxeter key in hand and split the nodes
where it had moved into "parallel arrows, harmless" and "clean, the real fault".
This is the same sweep after the relations were moved onto paths that name their
arrows, so a parallel pair can be stated, counted and mutated at.

### What was changed

* `arrowPaths` — an arrow is `(tail, head, key)`, a path is a tuple of arrows.
* `procedure` — steps 1 to 7 per arrow; step 5 divides by the arrow, step 7 reads
  each candidate's first arrow back as its relation and its tail back into the
  old quiver, step 6 and the carried-past relations name the composite they use.
* `procedure.isMutable` — no longer refuses a quiver with a parallel pair.
* `invariants` — the Cartan matrix counts arrow paths, exactly and cheaply.
* `search` — the illegal-relation check is over arrow relations.
* `arrowPaths.homDimensionByClosure` — the cheap count closes the commutativity
  relations to a fixed point, where `paths.numberOfPathsUpToRels` applied each of
  a subset once.
* `invariants.integerCartanMatrix` — and the key is **exact** wherever the cheap
  count is not provably right, which is wherever the ideal is not monomial. No
  closure makes the cheap count see a relation of three or more paths, and step 4
  produces one at every vertex with three arrows out.

### 1. The sweep, before and after

`mutationSearchDepthFirst` from every LNA of the length, `coxeterGuard = False`
so the corrupt region is visible, `coxeterKey` compared at every node against the
start's. One core.

| | | nodes | wrong key | parallel | clean | lines | seconds |
|---|---|---|---|---|---|---|---|
| `n = 6`, depth 5 | before | 14,693 | 4 | 4 | 0 | 1,789 | 28 |
| | after | 14,701 | **0** | 0 | 0 | 1,789 | 27 |
| `n = 7`, depth 5 | before | 94,446 | 79 | 75 | 4 | 7,175 | 254 |
| | after | 94,498 | **0** | 0 | 0 | 7,175 | 268 |
| `n = 7`, depth 6 | before | 336,760 | 339 | 277 | 62 | 20,683 | 866 |
| | after | 337,360 | **10** | 0 | 10 | 20,683 | 949 |

The node count rises by 8, 52 and 600: a parallel-arrow node is no longer
terminal. Lines are unchanged, exactly, at all three. The cost is 10% at depth 6,
which is the exact Cartan matrix against the cheap one, and it is not optional.

Three mechanisms, all three mis-counts:

* the *parallel* nodes -- 4, 75 and 277 of them -- had the key computed over
  vertex sequences, so a parallel pair contributed 1 to the Cartan matrix where
  it contributes 2;
* some *clean* nodes are the incomplete closure. The four at `n = 7` depth 5 are
  `40030` by `[1, 4, 2, 5, 2]`, by `[1, 2, 4, 5, 2]`, by `[1, 1, 5, 4]` and one
  more;
* the rest are relations of three or more paths, which the cheap count has no
  reading of and ignores, e.g. `34400` by `[1, 3, 4, 2, 2, 1]`.

The ten that survive at depth 6 are **one bad step and its descendants**: all ten
are reached from `30330` along the `[4, 1, 3, 1, ...]` family. Replaying `[1, 4, 2, 5, 2]` in both engines gives the **same quiver and
  the same `rels`**, and the key holds in one and moves in the other, which is
  what says it is the measurement.

### 2. What still moves the key

From the relation dual of `33030` at `n = 7` by `[4, 1, 3, 1, 3, 3]`, F-038's own
smallest clean case, the key moves at step 6 under the arrow model too, and there
the cheap and the exact Cartan matrices agree -- so it is the algebra. R-012
stands and the guard stays.

### 3. The classification is unchanged

`classifyLength` on both engines, same machine:

| | classes | rows | before | after |
|---|---|---|---|---|
| `n = 6` | 4 | 42 | 0.3 s | 0.3 s |
| `n = 7` | 6 | 132 | 1.2 s | 1.3 s |
| `n = 8` | 11 | 429 | 29.9 s | 33.4 s |

Class for class, size for size, identical at all three, and about 10% dearer --
the exact Cartan matrix where the ideal is not monomial, against the cheap count
everywhere.

### 4. What the region beyond a parallel pair looks like

From `3030` at `n = 6`, mutated at `[1, 3, 4, 1, 4]`, the quiver has two arrows
`1 -> 6` and one relation between the two parallel paths `5 -> 1 -> 6`. The old
gate refused all six vertices. The paper's criterion admits three, every one
keeps the Coxeter key, and mutating at 3 comes back out to a quiver with **no**
parallel arrows and a genuine commutativity relation
`5 -> 1 -> 3 -> 6 = 5 -> 1 -> 6` -- a quiver the search could not reach at any
depth before.

### 5. Does the new region reach anything? Not at these sizes

The point of walking through a parallel-arrow node is what lies beyond it, so:
for every LNA of the length **and its relation dual**, the set of LNAs the
guarded search reaches, with the gate allowing parallel arrows and with it
refusing them, at the same depth.

| | starts | lines reached, allowing | refusing | starts gaining | losing |
|---|---|---|---|---|---|
| `n = 6`, depth 6 | 74 | 801 | 801 | 0 | 0 |
| `n = 7`, depth 6 | 244 | 3,390 | 3,390 | 0 | 0 |

(The counts are the sum over starts of how many LNAs that start reaches, so a
line reached from two starts counts twice; what matters is that no start gained
or lost one.)

**So the region is reachable and walkable and yields nothing new here.** Two
reasons not to read that as "it never will". The comparison holds the *depth*
fixed, and entering the region and returning from it costs steps, so at depth 6
the part of it that can come back to a line at all is thin -- the one walk
looked at by hand, `3030` by `[1, 3, 4, 1, 4]` then 3, takes six mutations to
get back out to a quiver with no parallel pair, and that quiver is not a line.
And `n <= 7` is fully covered by the move rules with no search at all (F-021),
so there is nothing left for a search to find at these lengths whatever it walks
through. H-016.

Reproduce: `tests/test_parallel_arrows.py`; the sweep is a `visitor` on
`search.mutationSearchDepthFirst` comparing `search._coxeterKeyOrNone` at each
node, and the before column is the same script against `git show 78328e7`. The
reachability comparison patches `procedure.isMutable` to pass
`allowParallelArrows = False` and compares `search.linesReachedFrom` either way;
it is 84 minutes at `n = 7` depth 6 on one core.

---

## E-034 — Can the guarded search be fooled where the polynomial is known to fail?
*2026-09-18* · **not at depth 6, at the smallest collision** → H-015

F-038's guard refuses any step that moves the Coxeter polynomial. That is
necessary for a derived equivalence; H-015 asks whether it is sufficient. The
place to look is where the polynomial is known to be blind, and F-010 says
exactly where that is: cospectral quipus, the smallest collision at order 9,

    P^(1,4)_(1,0,1) = A_{9,(1,3)}^{(3,6)}   class 3060000
    P^(1,2)_(1,1,2) = A_{9,(1,4)}^{(3,4)}   class 3004000

Different trees, so **not derived equivalent**, yet one Coxeter polynomial —
confirmed here, both `(1, 1, -1, -3, -4, -4, -3, -1, 1, 1)`. If a guarded search
out of one reaches anything the other reaches, then a step the guard admits is
not a derived equivalence and H-015 falls.

Searching from each, from the member and from the relation dual:

| depth | guard | LNAs from `3060000` | from `3004000` | **shared** | time |
|---|---|---|---|---|---|
| 5 | on | 2 | 7 | **0** | 85 s |
| 5 | off | 2 | 7 | **0** | 45 s |
| 6 | on | 2 | 8 | **0** | 395 s |
| 6 | off | 2 | 8 | **0** | 190 s |

**Nothing shared, either way.** `3060000` is remarkably rigid — it reaches only
`6000030`, its own dual, at either depth — while `3004000` moves to seven or
eight. The guarded and unguarded searches return *identical* sets here, which is
consistent with F-038: at this depth the corrupt region is entered but does not
come back round to a line.

**What this is worth, and what it is not.** It is the sharpest single test
available and H-015 survives it. But a negative is a depth bound, not a proof,
and this probes **one** collision: order 10 has two collision groups and order 11
has four (F-010), none of them tried. It also cannot detect a guard-passing step
between two algebras that are cospectral for some *other* reason than being
quipus.

Reproduce: the pair is `python classify.py 9 --collisions`; the search is
`search.mutationSearchDepthFirst` from each with `coxeterGuard` both ways.

---

## E-033 — Is the mutation search sound?
*2026-09-18* · **no, and the fix costs 1.85× and changes no answer** → F-038, R-012, F-037

Prompted by the two ALARMs of E-032. The question is narrow and had never been
asked directly: **does `mutationSearchDepthFirst` stay inside one derived
equivalence class?** Every step is meant to be a tilting mutation, so the Coxeter
polynomial must be constant over the whole search tree — at every quiver reached,
not only at the lines it records.

### 1. Walk the tree with the invariant in hand

A `visitor` that computes `coxeterKey` at each node and compares it to the start,
aborting at the first mismatch. **It fails at `n = 6` in 7 seconds**: from
`3030`, the path `[1, 3, 4, 1, 4]` reaches a quiver whose key has moved from
`(1,1,-1,-2,-1,1,1)` to `(1,1,0,-1,0,1,1)`. Replaying it one mutation at a time
shows the last step producing a **parallel arrow**, `1 -> 6` twice.

### 2. Classify every wrong node

| | nodes | wrong key | parallel | cyclic | **clean** | lines | lines wrong |
|---|---|---|---|---|---|---|---|
| `n = 6`, depth 5 | 25,398 | 4 | 4 | 0 | **0** | 3,263 | 0 |
| `n = 7`, depth 6 | 609,474 | 604 | 507 | 0 | **97** | 37,911 | 0 |
| `n = 8`, depth 5 | 1,093,976 | 1,204 | 1,030 | 0 | **174** | 55,175 | 0 |

The parallel-arrow ones are a limitation of the model and are **harmless**:
`procedure.isMutable` refuses every vertex of a quiver that has parallel arrows
anywhere, so the node is terminal, and such a quiver can never be mistaken for a
line. Not one oriented cycle appeared at all.

**The clean ones are the fault** — acyclic, no parallel arrows, key moved,
nothing to stop the search descending. Smallest: `n = 7`, from the relation dual
of `33030`, path `[4, 1, 3, 1, 3, 3]`, where step 6 loses a commutativity
relation outright. Written up as F-038, retracted as R-012.

**No answer was wrong at these sizes.** All 96,349 lines collected carried the
starting key. The corrupt region exists but had not reached an answer.

### 3. The guard

`search.mutationSearchDepthFirst(..., coxeterGuard = True)`, now the default,
refuses a step whose key differs from the start's — R-005's third requirement,
applied per step rather than per rule.

| | without the guard | with it |
|---|---|---|
| wrong-key nodes, `n = 6` depth 5 | 4 | **0** |
| lines reached, `n = 6` depth 5 | 3,263 | 3,263 |
| core-seconds, `n = 6` depth 5 | 75 | 138 (**1.85×**) |
| core-seconds, `n = 7` depth 5 | 759 | 1,403 (**1.85×**) |
| LNAs losing a reached line, `n = 6`, `n = 7` | — | **0** |
| LNAs gaining one | — | **0** |

Comparing the *sets* of lines reached, from every LNA and from its dual, at
`n = 6` and `n = 7` to depth 5: not one line lost, not one gained. **Existing
results at these sizes stand unchanged.**

A cyclic quiver has no unimodular Cartan matrix, so `coxeterKey` raises there;
`_coxeterKeyOrNone` returns None and such a step is let through, because the
search does not descend from a cycle anyway. Without that, starting a search at a
cyclic algebra crashed — `tests/test_cycles.py` caught it.

### 4. The links of E-032 re-derived and replayed

A link is a positive claim, so each was found again and checked move by move:
every step admissible, no illegal relation, **no parallel arrow or oriented
cycle**, and the key held. All five pass.

| link | paths into the target | checked | steps |
|---|---|---|---|
| `n = 10` `34504030 -> 50505000` | 19 of 20 lines collected | 5 | 7 |
| `n = 10` `05040330 -> 33460000` | 9 | 5 | 7 |
| `n = 11` `030233030 -> 300330400` | 3 | 3 | 3–4 |
| `n = 11` `346004030 -> 060040400` | 4 | 4 | 3–4 |
| `n = 11` `302340030 -> 300403030` | 3 | 3 | 3–4 |

The first is F-037.

### 5. The ALARM itself, reproduced

The depth-8 search from `03033030` that raised it takes 8257 s on one core, so it
was split by first mutation and the branches run in parallel. It reproduces
exactly, and it is the clean mechanism of part 2:

* From the **member**, ten branches, **not one line reached at all** — everything
  the overnight run recorded from this side is the start itself.
* From the **relation dual**, branch `9` reaches one line correctly, and branch
  `4` reaches **four lines, all four wrong**, all of them `30233330`, which is a
  member of orbit `00330400`. No parallel arrows, no oriented cycle.

Bisecting `[4, 6, 4, 6, 9, 4, 4, 6]`, every step admissible and acyclic
throughout:

    steps 1-6   key (1, 1, -2, -3, 1, 4, 1, -3, -2, 1, 1)   held
    step 7 at vertex 4   -> (1, 1, -1, -2, -1, 0, -1, -2, -1, 1, 1)   moved
    step 8 at vertex 6   lands on the line 30233330, outside the class

So the ALARM was neither a broken orbit (H-013's guess) nor the alarm test's own
`polyOf` defect (E-032, part 4): it is one admissible-but-not-derived-equivalent
mutation at step 7 of eight, and the guard refuses it.

Re-running that one branch both ways settles it:

    coxeterGuard = False   4 lines, 4 WRONG, 534s   ['30233330']
    coxeterGuard = True    0 lines, 0 WRONG, 941s   []

1.76× here, and the false answer is gone.

**This is why the small-`n` sweeps found nothing.** The corruption needs a deep
enough tree to come back round to a line: seven clean steps, one bad one, then
one more. At `n ≤ 8` and depth ≤ 6 the corrupt region is reached but never
returns to a line, which is exactly what part 2's "lines wrong: 0" column says.

### 6. Which existing results the fix disturbs: none found

The guard only ever *refuses* a step, so it can only shrink what a search
reaches. Every **negative** in the record — "reaches nothing seeded", "stayed
apart to depth 8" — is therefore untouched. Every **positive** needed checking,
and the shallow ones are where most of them live: F-034 and H-014 rest on
depth-3 walks, F-036 and E-031 on depth-4 searches.

Comparing the sets of lines reached with the guard and without, from each LNA and
from its dual:

| | sampled | LNAs where the guard changes what is reached |
|---|---|---|
| `n = 10`, depth 3 | 300 of 4862 | **0** |
| `n = 10`, depth 4 | 150 of 4862 | **0** |
| `n = 9`, depth 4 | 300 of 1430 | **0** |
| `n = 6`, depth 5 | all 42 | **0** |
| `n = 7`, depth 5 | all 132 | **0** |

Together with parts 2 and 4 this says the damage was confined to depth 7 and
beyond, and the only wrong answer the record ever contained is the ALARM itself,
which was already excluded from E-032's unions by the alarm test. **E-032's
conclusions stand unchanged: 43–46 classes at `n = 10`, 84–115 at `n = 11`.**

### 7. The `break` that meant `continue`

`search.py` abandoned every remaining vertex at a node as soon as one mutation
there produced an illegal relation, rather than just that vertex — and the loop
runs over `reversed(vertices)`, so it lost every lower-numbered one. Fixed.
**It never fired in E-032**: `isIllegalRelation` prints when it triggers and all
three overnight logs contain zero such lines over 121 core-hours.

---

## E-032 — The overnight run: H-013 at `n = 10` and `n = 11`
*2026-09-18* · **`n = 10` settled to 43–46 classes; one prediction wrong; and an ALARM that indicts the search rather than the orbits** → E-033

`python overnight.py`, started 2026-09-17 15:46, budget 9 h, on 16 cores under
WSL. Three jobs, and all three reached a definite state:

| job | command | outcome |
|---|---|---|
| `merges10` | `merges.py 10 --depths 5 6 7 8 --jobs 7` | **finished**, exit 0, 00:38 |
| `merges11` | `merges.py 11 --depths 4 5 6 --jobs 7` | stopped on its budget, exit 2, 00:51 |
| `classify10` | `classify.py 10 --resume` | terminated at the deadline, 01:07 |

279 searches at `n = 10` (57.7 core-hours) and 3133 at `n = 11` (63.3), by depth
`{5: 122, 6: 122, 7: 26, 8: 9}` and `{4: 2415, 5: 718}`. Depth 7 and 8 are thin
because `settled(poly)` stops searching a group once its orbits have merged. The
slowest single search was 9691 s, at depth 8.

### 1. `n = 10` is finished, and H-013 was right twice and wrong once

| polynomial group | orbits | H-013 predicted | what happened |
|---|---|---|---|
| `(λ-1)²(λ+1)²(λ²+1)(λ⁴+λ³+λ²+λ+1)`, `C(2,4,5)`'s | 2 (69, 42) | merge, depth ≤ 7 | **merged at depth 6**, 9 searches found it |
| `(λ-1)²(λ+1)²(λ²+λ+1)(λ⁴-λ²+1)` | 4 (4, 2, 2, 1) | at least two stay apart | **all four stayed apart to depth 8** |
| `(λ+1)²(λ²-λ+1)(λ⁶-λ³+1)` = `T¹⁰+T⁹+T+1` | 2 (1, 1) | **no link to depth 8** | **merged at depth 7**, from both sides |

So 12 orbits fall to **at most 10** non-quipu classes, and the derived classes at
`n = 10` number between `36 + 7 = 43` and `36 + 10 = 46`, where H-013 said 43–48.

The wrong prediction is the one worth keeping. `34504030` and `50505000` are the
two the Coxeter polynomial can never separate — the pair `remark:Coxeter` of
arXiv:2310.08346 makes its point with, and the ones H-013 called singletons under
every move known. A depth-7 search links them in both directions, in 553 s from
`34504030` and 1951 s from `50505000`. **A link is a positive claim and the
search is now known to be unsound in some places, so this one is checked
separately in E-033 rather than believed here.**

### 2. `n = 11` got through depth 4 and most of depth 5

54 orbits in 20 polynomial groups, down to **at most 51** non-quipu classes, so
between `64 + 20 = 84` and `64 + 51 = 115`. Three merges, all first seen at depth
4 and all confirmed from both sides:

    030033030 <-> 300330400     28 searches
    040344030 <-> 060040400     12
    300340030 <-> 300403030     12

No group beyond those merged at depth 5, and the two largest groups — 9 orbits
each — stayed entirely apart. Rerunning the same command resumes from the
checkpoint.

### 3. `classify10` got nowhere worth keeping

1010 of 4862 rows attempted in 9 hours, 31 resolved and 5 still unresolved at
depth 6. It is an independent route to the `n = 10` count and it is far too slow
to be one; `merges.py` answered the same question in a fraction of the time
because it only searches what the moves leave over. **Do not schedule
`classify.py 10` again as a whole-range run.**

### 4. The ALARM

Two depth-8 searches, from `03033030` and `30330300`, reported reaching orbit
`00330400`, which carries a different Coxeter polynomial. H-013 said an alarm
"would refute F-032's orbits". It does not: both orbits are internally
consistent, each carrying exactly one polynomial over all its members (4 and 142
of them). What the alarm indicts is the **search**. That is E-033.

Two things about the alarm test itself, found while reading it:

* `polyOf` is built from the leftover orbits only, so `polyOf.get(other)` is
  `None` for any orbit a seed reaches. A leftover linking to a **quipu** orbit —
  which would be the most interesting result the run could produce, an LNA the
  theorem misses turning out to be in a theorem class after all — is therefore
  reported as an ALARM and **excluded from the union**, not recorded as a merge.
  It did not happen here, but the test would have hidden it.
* An alarm does not stop the run or mark the group, so the two alarms sat in the
  log for five hours.

---

## E-031 — Is reorientation a mutation, and does it help the search?
*2026-09-17* · **yes, and it is the merge step rather than the search that needed it** → F-036

Suggested from outside the code: all orientations of a relation-free tree should
be mutation equivalent, by mutating at a source -- which only flips the outgoing
arrows -- and then at each newly created source, with left mutation at sinks for
the other direction. The classification has been merging classes on a shared
hereditary form all along, which is a statement about mutation classes resting on
a fact about derived ones, so this is the step in between.

### 1. It is true, and the sequence can be written down (F-036)

Right mutation at a source of a relation-free tree quiver reverses exactly the
arrows there, creates no relations and does not renumber -- 2339 cases over every
tree and orientation at orders 3 to 7, no failures, and the same for left
mutation at a sink. `reflections.reflectionSequence` turns one orientation into
another by flipping every vertex on one side of a differing edge, in topological
order; verified against the engine at orders 4 to 10, every step admissible, 5568
reorientations, no failures.

Right mutations **alone** already connect every orientation of every tree up to
order 8 -- which matters because the search walks only those -- but the worst
distance grows: 4, 6, 9, 12, 16 at orders 4 to 8, against 3, 3, 6, 6, 10 when
sinks are allowed too.

### 2. It does *not* widen a bounded search

Allowing a search to jump to any orientation whenever it reaches a relation-free
quiver (`reflections.linesReachedThroughReflections`), against the plain search
from the same start:

| start | depth | plain | with reorientation |
|---|---|---|---|
| `kA_7` | 2 | 5 LNAs | 5 |
| `kA_7` | 3 | 8 | 8 |
| `kA_8` | 2 | 5 | 5 |
| `kA_8` | 3 | 9 | 9 |

Not one new LNA, and the reason is in part 1: a right mutation at a source *is* a
reflection, so the plain search already performs them where they are cheap. What
the lemma adds is the reflections that are **not** cheap -- and those do not lead
anywhere new within the depth either. Seeding backwards, from every one of the
128 orientations of each quipu of order 8 at depth 2, reaches 3 LNAs for the line
and 0 or 1 for every other quipu: the hereditary side is simply a long way from
any LNA.

### 3. It is the merge step that needed it

`mergeReport` merges two classes when both reach the same tree. Searching every
LNA to depth 4 and pairing the ones that reach the same tree:

| | `n = 7` | `n = 8` |
|---|---|---|
| LNAs reaching a relation-free quiver | 23 of 132 | 26 of 429 |
| pairs reaching the same tree | 79 | 80 |
| of those, pairs reaching **isomorphic quivers** | 61 | 65 |
| pairs whose orientations must be joined | **18** | **15** |

Those merges are derived equivalences until the orientations are joined, and
joining them takes 4 to 11 mutations, which is beyond any depth the pipeline runs
at. `reflections.mutationBridge` produces the whole path and the engine confirms
where it lands.

**A false start worth recording.** The first version of
`relationFreeQuiversReached` recorded what the search of the *opposite* algebra
found without carrying it back through the opposite, so half the orientations in
each list were reversed. It made the answer to part 3 come out as 4 of 79 at
`n = 7` and 0 of 80 at `n = 8`, where the true counts are 18 and 15 -- the
measurement looked like a nearly-empty result when it is a fifth of the pairs.

### 4. What it does not do: H-012

The natural hope was that the bridge would close H-012's gaps -- the 8 LNAs at
`n = 8` and 44 at `n = 9` that the known moves do not join to their stripped
form. It cannot: **none of those 52 rows reaches a relation-free quiver at all at
depth 4**, on either side of the pair, so there is no tree to bridge through.
Recorded against H-012.

---

## E-030 — Two other families, measured by Coxeter polynomial
*2026-09-17* · **no tree outside the quipu shape; quipus *with* relations carry every class the theorem misses** → F-033, F-034, F-035, H-014

The question: the quipu theorem names a class by a tree with no relations, and
every LNA it does not cover has to be classified some other way. Is there a
second family that does for those what quipus do for the almost separate ones?
Two candidates were measured, both through the Coxeter polynomial, which is a
derived invariant and forces the number of simples — so a candidate can only
match an LNA of its own length, and a difference settles it.

### The instrument

`invariants.coxeterCoefficients`. For a quiver with no oriented cycles the Cartan
matrix is unimodular, so

    det(lambda I - Phi) = det(lambda C^T + C),

which is a determinant of integers and `lambda` with no inversion in it. Taking
it at `n + 1` points and interpolating gives the polynomial as an integer
coefficient tuple: exact, hashable, and a hundred times faster than the symbolic
route — 16796 LNAs at `n = 11` in 19 s.

`coxeterTables` turns that into the three tables a search matches against: every
LNA's polynomial, every quipu's, and every LNA's **status** — in a quipu class by
F-032's moves (QUIPU), in none because no quipu of the order carries its
polynomial (NOT_QUIPU), or neither (UNPLACED). It reproduces F-032 exactly:
1421/9/0 at `n = 9`, 4600/260/2 at `n = 10`, 14149/2631/16 at `n = 11`.

### 1. Every tree, not only the quipus (F-033)

`python families.py trees 9 10 11` — and 12.

| order | trees | not quipus | cospectral with a quipu | **leads** |
|---|---|---|---|---|
| 9 | 47 | 29 | 3 | **0** |
| 10 | 106 | 70 | 0 | **0** |
| 11 | 235 | 171 | 7 | **0** |
| 12 | 551 | 424 | 15 | **0** |

F-031 asked this of the trees of maximum degree three; these are all of them,
694 non-quipu trees over the four orders. 25 of them do share a polynomial with
some LNA — but in every case every LNA under that polynomial is one the moves
place in a quipu class, and the tree is cospectral with that quipu rather than
isomorphic to it. Two tree algebras are derived equivalent exactly when the trees
are isomorphic, so those are refuted outright, with no search.

### 2. Quipus that carry relations (F-034)

`python families.py quipus 9 --min-arrows 2`, and the same at 10 and 11.

Enumerated: each quipu of the order, each orientation of its edges up to the
tree's automorphisms, each admissible monomial ideal — an antichain of directed
paths under "is a contiguous subpath of". The relation-free ideal and the
linearly oriented line are left out, being the quipu theorem's own case and the
LNAs themselves.

| order | shortest relation | ideals walked | matching | polynomials covered |
|---|---|---|---|---|
| 9 | 2 arrows | 370 483 | 3677 (2820 up to isomorphism) | **2 of 2** |
| 10 | 2 arrows | 3 411 263 | 306 624 | **7 of 7** |
| 11 | **3 arrows** | 5 465 194 | 1 246 011 | **20 of 20** |

Every Coxeter polynomial of an LNA outside a quipu class is carried by quipu
algebras with relations, in quantity — 1746 of them on `3033030` alone at
`n = 9`, over 16 different quipu shapes.

**Confirmed from the other side.** A polynomial match is necessary and not
sufficient, so the classes were also walked: every quiver a mutation search out
of an LNA reaches is in its class by construction, and `reachedQuipuAlgebras`
keeps the ones that are quipus with monomial relations. Walked from **every** LNA
outside a quipu class, and its dual, to depth 3:

| | `n = 9` | `n = 10` | `n = 11` (sample of 200) |
|---|---|---|---|
| LNAs outside a quipu class | 9 | 262 | 2647 |
| reaching a quipu with relations | **9** | **262** | **200 of 200** |
| reaching none | 0 | 0 | 0 |
| confirmed per LNA: min / median / max | 8 / 16 / 18 | 3 / 20 / 84 | 5 / 27 / 117 |
| distinct algebras confirmed | 178 (depth 4) | 3510 | -- |

Every algebra reached this way is in the enumeration — the only things reached
and not enumerated were the linearly oriented lines, which are the LNAs. The
`n = 10` walk takes 7 minutes and `n = 11` would take an hour and a half, so
`n = 11` is a random sample of 200 of its 2647 rows, seeded, and every one of
them reaches something too.

**And what they reach is not arbitrary.** `python families.py members 9` prints
the confirmed members per class, simplest first, and seven of the nine LNAs at
`n = 9` reach the *same quipu* — `P^(6)_(1,1)`, the line on eight vertices with a
pendant at the second — carrying their own relations shifted by one vertex with
one absorbed into the branch. That is the raw material for H-014's second part,
which is the part that would make this a theorem rather than a census.

**The smallest instance of the phenomenon is at order 4.** `D_4` with a single
two-arrow relation has the Coxeter polynomial of `kA_4`, and **one** mutation
takes it there. So a quipu with relations being derived equivalent to a line is
not exotic; what is new is that it happens for the lines the theorem cannot name.

### 3. A relation of two arrows is not free on a quipu (F-035)

`python families.py free 4 5 6 7 8`. Deleting every two-arrow relation and
comparing the polynomial:

| order | ideals with one | polynomial kept | **changed** |
|---|---|---|---|
| 4 | 11 | 7 | **4** |
| 5 | 72 | 48 | **24** |
| 6 | 543 | 300 | **243** |
| 7 | 4160 | 2138 | **2022** |
| 8 | 34938 | 15337 | **19601** |

The control passes: on the **linearly oriented line** the polynomial is kept
every time, which is `corollary:lengthtworelations` of arXiv:2310.08346 and
F-028. Off the line it fails immediately — the order-4 counterexample above is
the smallest. So `--min-arrows 3`, which is what makes order 11 affordable, is a
real restriction of the family and not a normalisation, and the order-11 run is a
statement about ideals whose relations all have three arrows or more.

### 4. Relation-free sightings, as instrumentation

`search.relationFreeSightings` records every quiver a search reaches with no
relations left, with whether its underlying graph is a tree, whether it is a
quipu, whether the quiver has an oriented cycle, and the path that got there;
`classify.py --sightings FILE` writes them as JSON lines. Nothing is recorded
unless a sink is open, so it costs nothing when it is not asked for. It answers a
question nobody had asked of the searches: the hereditary algebras they pass
through are collected and all but the first thrown away, and whether any of them
is *not* a tree has never been looked at.

**First measurement: `python classify.py 9 --sightings` records none at all.**
That is the expected answer and worth having written down. The quipu classes are
named by the theorem without a search, and the only rows the classification does
search at `n = 9` are the nine in no quipu class -- which contain no hereditary
algebra, so there is nothing for a search to find. The instrument will only have
something to say where a search runs into a class that *does* have one, which
means `--form-depth` at a length with an unnamed class, or the deeper resolving
runs of `merges.py`.

---

## E-029 — Reading `proposition:doubleMutation`, and what it does to coverage
*2026-09-17* · **a mechanism, found by reading; n = 9 needs no search, n = 10 is 16 orbits** → F-032

The first session run locally, with the `.tex` sources of all three papers to
hand. NOTES item 5 said to look for mechanisms before rules; this is the third,
and the largest.

1. **Read** the proposition and its proof (`main.tex` lines 331–497 of
   arXiv:2310.08346v1). Replaced the second-hand lead in the literature summary.
2. **Implemented** it as an interval rewrite, dual through F-026, `s = 1`
   extension behind `allowSource`. Reproduced `example:mutationToA11_5` steps
   `L_8`, `L_9` and `example:A13tworelations` steps `R_1`, `R_1^2` exactly.
3. **Verified** against the engine at `n = 5..10`, 14 processes: 17556
   confirmations, 0 failures, 1 min 22 s for `n = 9, 10`.
4. **Measured** coverage with and without the table, the free move, and the
   extension. The extension changes nothing (`doubles, paper only` gives the same
   numbers at `n = 7, 8, 9`). Interior-only (`s > 1` and `t < n`) gives 273 / 429
   and 770 / 1430 at `n = 8, 9`, with or without the free move.
5. **Named what is left** by Coxeter polynomial against the quipu polynomials of
   the order (34 at `n = 10`, 60 at `n = 11`, matching F-010's collision counts),
   and by the two implemented non-piecewise-hereditary certificates.
6. **H-012, by known moves only**: with the double mutation, edge moves and the
   rule table (all mutations), 8 of 429 LNAs at `n = 8` and 44 of 1430 at `n = 9`
   are not joined to their stripped form. That is a statement about the known
   moves, not a counterexample; nothing settled.
7. **H-011's sharp question**: of the 262 rows left at `n = 10`, 190 have a
   relation at both source and sink (73 %); at `n = 11`, 1743 of 2647. Not a
   characterisation — but the question has changed, since what is left is no
   longer a gap in the rules (F-032).
8. **What an interior application does** (`s > 1`, `t < n`), `n = 6..10`: at
   `n = 10`, 7164 applications; maximum overlap down in 1416, up in 1416, same in
   4320; relation count −1 in 1430, +1 in 1430. So interior moves *do* lower
   overlap when bystanders cross `r`, while on an isolated pair they only slide
   it. A claim to the contrary was written into H-010 and corrected before
   commit.
9. **Relation dual.** The first `merges.py` smoke test at `n = 10`, depth 3,
   found 18 links and every one was a relation dual, reached at depth 0 because
   the search starts from each member's dual. Closing the orbits under it is free
   and takes `n = 10` from 16 leftover orbits to **12 in 7 polynomial groups**,
   `n = 11` from 86 to **54 in 20**. So the derived classes number 43 to 48 at
   `n = 10` and 84 to 118 at `n = 11` (H-013).
10. **Reading, not yet used**: `lemma:taupathimpliesnotpwh` certifies both members
   of `example:A10double`, which A9, A13 and vertex deletion all miss.

11. **Sweep for further mechanisms, negative.** arXiv:2310.08346 §2 has exactly
    two derived equivalences (the free move and this one). arXiv:2305.06642's
    `algorithm:CRswap` needs almost separate relations and is what the seeding
    already encodes; `corollary:2Rels` is the free move restricted to that case.
    arXiv:2112.08129 is the procedure itself. No further *merge* mechanism in the
    three papers; the one unused tool is a *certificate*,
    `lemma:taupathimpliesnotpwh`.

Reproduce: `python overlaps.py 9 10 11 --free --doubles --no-rules`, and
`pytest tests/test_double_mutation.py` (the `n = 9, 10` engine checks are
`slow`).

**What this makes obsolete in the handover plan.** The raised-bound rule
discovery (`--max-arrows 7 --max-width 8` interior, `--extend` again): its purpose
was coverage, and the table adds nothing at `n = 10` on top of this. Not run.

---

## E-028 — Checkpointing the classification, and what a resumed n = 8 gives
*2026-09-17* · **the published table, out of two interrupted halves**

E-008 records that a long classification does not survive the night, and F-014
records the cost: the n = 10 run named 61 classes and kept none of them, because
only the search step wrote anything as it went. The naming and resolving steps
now write the table after every class and record what they finished in a sidecar
JSON file beside the CSV.

Checked by interruption rather than by argument. `classifyLength(8, ...)` with a
budget of zero seconds stops inside the search with 10 of the 429 rows still
unplaced and exits 2; resumed, it finishes and gives

    133, 65, 64, 64, 40, 26, 13, 10, 9, 4, 1

which is arXiv:2305.06642's n = 8 table exactly, with nothing left as a
candidate. Ten tests in `tests/test_checkpointing.py`, ~54 s.

**One thing the first version got wrong.** `stoppedEarly` was computed as "the
deadline has passed by the time the run returns", which is not the same as "a
step broke out". A zero budget at n = 7 expires before the first check and still
leaves a complete classification, because seeding places that whole length
outright -- and the run reported itself as stopped and unfinished, which would
send someone to resume a run with nothing in it. It now means a step actually
broke out of its loop, and is pinned as a test.

**What is still not checkpointed, and deliberately.** `probe.py` holds its
search in memory and prints at the end, so the deep run H-010 asks for -- seven
mutations at clearance 9, where six already took 43 minutes -- either completes
or is lost. `overnight.sh` runs it under a hard timeout for that reason rather
than pretending otherwise. Making it resumable is the obvious next piece of work
if that probe is going to be run repeatedly.

---

## E-027 — The free move, the square walked instead of searched, and the trees
*2026-09-16* · **the free move beats the whole table; two new families; no non-quipu tree reached** → F-028, F-029, F-030, F-031

Four threads, all suggested from outside the search, and the cheapest of them is
the largest result this project has had.

### 1. Relations of two arrows are free (F-028)

`corollary:lengthtworelations` of arXiv:2310.08346 has been sitting in
`research/literature/` unused since that paper was read. Deleting every
two-arrow relation keeps the Coxeter polynomial in all 4861 cases at `n = 3..10`
and keeps the quipu name in all 44320 cases at `n = 3..13`. Added to the orbit
computation it merges 20052 pairs at `n = 12` that the 1794 verified rules of the
table at the time do not, and cuts what a search must still place by 76% at
`n = 9` and 90% at `n = 8`.

The reduced space is exactly the LNAs of one fewer vertex, by shortening every
relation by one arrow — checked as a bijection, not just a count, for
`n = 4..13`.

### 2. Walking the square instead of searching for it

NOTES backlog 26. Open a relation with one mutation — F-027 says that always
gives a 2-by-k square — then mutate at consecutive vertices along the side it
opens. The cost is linear in the relation's length, where a search is exponential
in the depth, so a family's later members cost no more than its first. The
instrument was validated against F-020's lone slide, which it reproduced out to
`d = 9` in 13 seconds; discovery had reached `d = 7` at far greater cost.

**The march must be allowed to repeat its first vertex.** A first version
advanced one vertex per mutation and found nothing at all, because the two known
end families are `[1, 1]` and `[2, 2]`. That is worth recording: a walk that
cannot stand still cannot see either of them.

| planted | where | outcome |
|---|---|---|
| a lone relation, `l = 3..6` | interior | nothing — the square closes only by undoing itself, at every length, not just F-027's `l = 5` |
| a long relation and a two-arrow one, all gaps | interior | nothing but the two-arrow relation sliding past; the long one is a pure spectator |
| two relations of ≥ 3 arrows, `L, m = 3..7`, all gaps | interior | nothing, in 305 configurations |
| the same, all gaps ≥ 2 | either end | nothing |
| an overlapping pair, gap 1 or 2 | interior | **F-030**, the pair-to-triple family |
| a relation at an end | either end | **F-029**, the doubling |

So the square is a real mechanism and a cheap one, and what it finds is
concentrated exactly where F-022 and F-024 said the action was: on relations
that overlap, or against an end. A relation with room around it does nothing,
whatever its length and whatever it is next to.

### 3. The two families, and what they cost the story

F-029 is not expressible as a table rule at all — the honest conclusion is that
the encoding needs widening, which is NOTES backlog 27. F-030 is expressible, and
the table already held its first two members and none of the rest, which is
H-008's shape for the third time.

Between them and the free move, **`A_8` is fully covered with no search**: 21
orbits, nothing left. `A_9` falls from 380 orbits and 222 rows needing a search
to 77 and 37.

**A false start worth recording.** The collapse directions of F-029 were first
written by inverting the doubling's condition and sequence by hand. Both were
wrong: the sequence, because the procedure relabels and a left mutation at a
vertex is not undone by a right mutation there — the collapse is two right
mutations at the *source*; and the condition, which fired on 97 cases where 282
were available. Defining each collapse as "the LNA whose doubling is this one"
fixed both at once, and all four moves then fire 907 times apiece over `n = 7..10`
with no failures.

### 4. What is left at n = 9, now that it is small enough to read

37 rows in 77 orbits, and they have a property in common: **every one has a
relation at the source and a relation at the sink**, and every one is already
reduced. Only 1 of the 37 is certified non-piecewise-hereditary. At `n = 10` the
same two counts are 670 and 660 of 887, so the characterisation is strong there
but not complete. Recorded against H-011, whose mechanism it is the natural limit
of: an LNA with both ends occupied has no free end to walk a run to.

### 5. Trees that are not quipus (F-031)

Every tree of maximum degree three up to order 12, tested for quipu-ness and then
compared by Coxeter polynomial against every LNA of the same length. The first
non-quipu appears at order 10 and is unique — the centre with three neighbours,
each carrying two leaves, which is the tree the question was asked about. Eleven
non-quipu trees over orders 10, 11 and 12; 80444 LNAs compared; not one shared
Coxeter polynomial.

---

## E-026 — The dual as a mirror, and what a rule walks through
*2026-09-16* · **410 duals, all holding; every intermediate a square with a side of two; no shortcut survives** → F-026, F-027, R-011

Four things suggested from outside the search, all cheap, and the first of them
corrects a finding made the same day.

### 1. The proper mirror of a rule

F-025 read an asymmetry between the two ends of the quiver off a comparison
between a rule at the sink and *the same pattern* at the source. That is not the
mirror. The mirror is the relation dual: reverse every arrow **and** exchange
right mutation for left.

| | |
|---|---|
| at the sink | `(0:3) (1:6) -> (0:2) (1:6)` via `[2, 2]` -- 4 confirmations, 0 failures |
| the same pattern at the source | 1 confirmation, **3 failures** |
| its **dual** at the source | `(0:6) (4:3) -> (0:6) (5:2)` via `[-7, -7]` -- 4 confirmations, **0 failures** |

Checked at `(l, m)` = (3,6), (4,7), (3,4), (5,6). The pattern's dual is a pair
sharing an *end*, not a pair sharing a *start*, which is why comparing a pattern
with itself at the other end says nothing. R-011.

### 2. Closing the table under it

Whether the sequence's **order** reverses under the dual was the one thing not
obvious. Over 50 rules sampled from both halves of the table, order **kept**
works for all 50 (8 of them exclusively; the other 42 have sequences symmetric
enough that both work) and order reversed works for none exclusively. So the
order is kept.

Then, over the whole table: 1384 rules, **none self-dual**, **410 duals
missing**, verified at up to four lengths each --

> **410 hold, 0 fail, 0 never apply**, in 106 s on four processes.

The table is generated closed now (364 floating, 1430 anchored). Coverage barely
moves -- 7 rows at n = 10, none at n = 9 -- because those orbits were already
joined another way. The value is that it is free, that it halves what a search
has to look for, and that it is what corrected F-025. F-026.

### 3. What a rule walks through

Every multi-mutation rule in the table run one step at a time, each intermediate
quiver classified:

| | |
|---|---|
| commutative squares | **1364**, sides `2 x k` for k = 2..8 |
| squares with a short side other than 2 | **0** |
| a line again, mid-sequence | 336 |
| anything else | 5 |

So a mutation leaves the line only into a square with a side of exactly two, and
a rule is: open a relation into such a square, do something along its long side,
close it back. Exactly the structure the search has been finding by brute force.

**Tried and it does not immediately give a construction.** Opening the lone
relation of `00500000` in A_10 into its 2-by-4 square and searching four
mutations over the square's vertices finds one way back to a line: `[-3]`, the
undo. A square with nothing to interact with closes only onto itself, which is
F-023's lesson again -- the companion relation is the whole point. F-027.

### 4. Whether mixing directions shortens the rules already known

**Mixed sequences are not an unexplored region.** `localMutationSequences` tries
both signs at every vertex at every step, so every run so far has been free to
find them, and 274 of the table's 1794 rules do mix a left mutation with a right
one -- 82 floating and 192 anchored, almost all of them two or three mutations
long.

**And no rule in the table got shorter.** 150 rules of three mutations or more
were sampled; for each, one LNA it matches, and a search at one mutation fewer
over the vertices of its window. Three came back with a shorter sequence at that
LNA:

| rule | listed | shorter, at one LNA |
|---|---|---|
| `(4:2) -> (0:2)` | `[5, 4, 3, 2]` | `[-2, -7, -8]` |
| `(5:2) -> (0:2)` | `[6, 5, 4, 3, 2]` | `[-2, -8, -9]` |
| `(0:2) -> (6:2)` | `[-3, …, -8]` | `[1, 9, 8]` |

All three are the lone short-relation slide of F-020, which would have been the
interesting place to find a shortcut -- and **none of the three is a rule**.
Stated as floating rewrites they give 1 confirmation and 21 failures apiece;
anchored to the left end, 1 confirmation and 8 failures. They work at the single
LNA the search tried, where the window is flush against both ends of the
shortest quiver its width fits in, and nowhere else. Checked for every d from 1
to 7 with the same answer.

**So F-020's one mutation per arrow travelled stands**, and this is the evidence
against the obvious objection to it. A run that finds a shorter sequence for one
LNA has found nothing until `verifyMove` says otherwise.

**The limits of this, stated so it can be redone properly.** One matching LNA per
rule, and mutations only within one vertex of the window. A shortcut that needs
to reach further out, or that only applies at some positions, would not show up
here.

---

## E-025 — Discovery with the bounds raised, and probes deep and wide
*2026-09-16* · **3045 rules, n = 8 to 98%, and H-010 tested two deeper** → F-024, F-025

E-024's residue said what to do: of the LNAs at n = 9 for which no rule had the
pattern at all, 32 of 33 contained a relation of five arrows or more, and every
run so far had stopped at five arrows in a six-arrow window, where such a
relation cannot sit beside another. So: raise the bounds, and probe the
configurations the findings actually turn on.

### The discovery run

```bash
python discover.py --anchor both --max-arrows 7 --max-width 8 \
    --anchor-lengths 13,14 --jobs 3 --verify-cap 12
```

| stage | |
|---|---|
| patterns x ends x lengths | 412 x 2 x 2 = 1648 searches, 3 mutations each |
| rewrites described | 5807, in 6146 s |
| recurring at both lengths | 3826 |
| verified with no failures | **3045**, in 579 s |
| neither listed nor a floating rule restricted to an end | 2929 |
| changing the orbit partition at lengths 6 to **11** | **728** |

Two hours of search, ten minutes of verification. 1469 of the fresh rules are at
the source and 1467 at the sink, which is the consistency check the relation
dual demands.

**The criterion had to change with the bounds, and this is the trap.** A window
of nine arrows does not fit in A_9 at all, so judging by what changes the
partition at n <= 9 -- which is what E-023 and E-024 did -- *cannot* select a
wide rule however useful it is. Judged that way this run yields 209 rules, all
of window 7 or 8. Judged at lengths 6 to 11 it yields **728**, of which 208 have
a window of nine arrows or more. The earlier curations should be read with that
in mind: they were not wrong at the lengths they measured, but they could not
see past them.

**Coverage, with no mutation search at all:**

| n | LNAs | before this run | after |
|---|---|---|---|
| 7 | 132 | 100% | 100% |
| 8 | 429 | 95% | **98%** -- 10 rows left |
| 9 | 1430 | 73% | **84%** |
| 10 | 4862 | 55% | **63%** |
| 11 | 16796 | 43% | **47%** |

The measurement now reaches n = 10 and n = 11, which it had not before; at 16 s
for n = 10 and about four minutes for n = 11 there was never a reason not to.

### The probes

`probe.py`, written for this run, plants one named pattern and enumerates what
the mutations near it reach, reporting the arrows a run can actually rewrite.

**The frozen pair, deeper and honestly interior (F-024).** The earlier probes
allowed mutations at every vertex of A_13; re-run in A_21 where the ends are out
of reach, `(1:3) (2:3)` reaches 2 LNAs at three mutations, 4 at four, 4 at five
and 6 at six -- against 8, 14, 22 and 36 with an end in reach. None of them
lowers the overlap. Six mutations *with* an end in reach does lower it, to zero,
by walking the relation down to arrow 1; that sequence is not translation
invariant and fails at every shift tried.

**Long pairs, in the interior.** `(1:3) (2:6)`, `(1:5) (2:6)`, `(1:5) (2:7)`,
`(1:3) (2:7)` at four mutations, and the equal pairs `(1:6) (2:6)` and
`(1:7) (2:7)`: every one frozen, and the overlap goes *up* in a third to a half
of what they reach.

**Long pairs at the ends, which is where the new family came from (F-025).** The
same four against each end at three mutations: nothing at all moves at the
source, and at the sink every one loses an arrow off the shorter relation --
`(1:3) (2:6)` and `(1:3) (2:7)` going to overlap 0 outright.
`sinkShortRelationShrinkRules` generates that family and it is verified for
every 3 <= l < m <= 9, 21 members, 4 confirmations apiece, no failures. The
mirror at the source gives 1 confirmation and 3 failures.

**A run of three no longer dissolves when the relations are long.** F-022 had it
that a run of three heavily overlapping relations comes apart where a run of two
does not, on the evidence of `(1:3) (2:3) (3:3)` and two others. At three
mutations `(1:3) (2:6) (3:7)` and `(1:5) (2:6) (3:7)` reach two LNAs each and
neither lowers the overlap. So the dissolution of a run of three is not a
property of the run; it is a property of the *short* runs that were tested, and
what it probably costs is mutations -- F-020's one-per-arrow-travelled again.
Do not quote F-022's run-of-three line without that qualification.

### What to do next

The bounds can go up again -- `--max-arrows 9 --max-width 10`, and the interior
run at the same bounds, which this session did not get to. And the whole
judgement should now be made at lengths 6 to 11 as a matter of course, since it
is affordable and the alternative silently discards every wide rule.

---

## E-024 — Widening the rules to tolerate a bystander
*2026-09-16* · **625 verified, and A_7 needs no search at all** → F-023, H-011

F-023 said what stops a known rule from firing is a relation in its window that
it does not touch. This is that read as a construction rather than a diagnosis:
take each rule in the table, put one untouched relation -- a *spectator* --
somewhere in its window, growing the window by up to three arrows to make room,
and let `verifyMove` decide.

```bash
python discover.py --extend --jobs 4
```

| stage | |
|---|---|
| widenings generated from the 368 rules then in the table | 10609, in 13 s |
| of those, firing on an LNA no search had placed at n <= 9 | **1008** |
| verified with no failures | **625**, in 474 s |
| changing the orbit partition at n <= 9 | **270** -- 125 floating, 145 anchored |

Eight minutes, no search, no mutation run speculatively. The filter is what makes
it affordable and is worth keeping: generate freely, throw away everything that
would not fire on a row still needing a search, then verify.

**Coverage with no search at all.**

| n | theorem | before this batch | after |
|---|---|---|---|
| 6 | 81% | 100% | 100% |
| 7 | 67% | 96% | **100%** |
| 8 | 54% | 81% | **95%** -- 23 rows left of 429 |
| 9 | 43% | 60% | **73%** -- 392 of 1430 |

A classification of A_7 is now a table lookup. At n = 8 twenty-three rows need a
mutation search and at n = 9, 392.

**The number H-011 said to watch stayed small.** Re-running the blocked-rule
diagnostic -- for each unplaced LNA, the rule whose left-hand pattern is present
with the fewest extra relations in its window:

| | n = 8 before | n = 8 after | n = 9 after |
|---|---|---|---|
| blocked by a bystander | 126 | 18 | 359 |
| **no rule has this pattern at all** | 29 | **5** | **33** |

So the mechanical half is still the whole story: what is left is overwhelmingly
more of the same, and another widening pass is the obvious next run.

**And the 33 turn out to say the same thing.** Looked at by hand, they are
almost all a pair of relations one of which is *long*: `(1:3) (2:6)`,
`(1:5) (2:6)`, `(1:5) (2:7)` and the like. 32 of the 33 contain a relation of
five arrows or more and 23 contain one of six or more -- and discovery has never
been given a pattern like that. Both runs used `--max-arrows 5 --max-width 6`,
so a six-arrow relation could not appear beside another at all. This is F-013's
lesson again: *absence of a pattern from the table is evidence about the search,
not about the mathematics*. Raise the bounds before concluding anything about
these.

**What this does not say.** Every one of these rules was verified, but 355 of
the 625 are not listed, and the 270 that are were chosen for changing the
partition at n <= 9. That is a curation against the lengths measured, not a
claim about n >= 10. Re-run the command.

---

## E-023 — Discovery against the ends of the quiver
*2026-09-16* · **630 anchored rules, and coverage at n = 6 becomes complete** → F-023

The first run of `discoverAnchoredMoves`, on the framework F-022 added.

```bash
python discover.py --anchor both --max-arrows 5 --max-width 6 --jobs 4 --verify-cap 12
```

74 patterns x 2 ends x 2 lengths (A_11 and A_12) = 296 searches at three
mutations, margin 3.

| stage | |
|---|---|
| rewrites described | 1344, in 286 s |
| recurring at both lengths | 892 |
| verified with no failures | 724, in 70 s |
| a floating rule restricted to an end | 94 |
| genuinely anchored | **630** -- 315 at each end |
| changing the orbit partition at n <= 9 | **229**, and those are what is listed |

**A first attempt at the same run had to be abandoned**, and why is worth
recording. `verifyMove` enumerated the LNAs by building a path algebra for each,
which at length 12 is 58786 of them and six seconds -- per rule, and there were
886 to check. The enumeration is now cached as relation-length rows
(`nakayama.allRelationLengths`), the algebras built only where a rule actually
matches: 0.3 s instead of 6.5, and the verification of all 886 fell from hours
to 70 seconds. Anything that verifies many rules over the same lengths should go
through that function.

**What the run cost and bought.** Ten minutes end to end. Coverage with no
search at all: 100% at n = 6 (from 83%), 96% at n = 7 (72%), 81% at n = 8 (57%),
60% at n = 9 (45%).

**What is still not reached, and the next question.** 567 rows at n = 9, all of
them heavily overlapping, 306 at overlap 2. The diagnostic that pointed at the
spectators -- for each unplaced LNA, the rule whose left-hand pattern is present
with the fewest extra relations in the window -- says at n = 8 that 126 of 155
are blocked by a bystander and 29 by having no rule at all. Run it again after
the next batch: the count of "no rule has this pattern" is the one to watch,
because it is the part more discovery cannot fix.

---

## E-022 — Whether the relation dual widens the move orbits
*2026-09-16* · **it halves the orbit count and adds no coverage**

The relation dual -- reverse every arrow, renumber -- is one of the three
class-preserving operations of arXiv:2305.06642 and holds for *any* LNA, not
only an almost separate one (`nakayama.relationDual`). It is free, it is not in
the move orbit, and the obvious thought is that adding it would carry rows
across the overlap line for nothing. It does not.

| n | floating | + anchored | + anchored + dual |
|---|---|---|---|
| 7 | 95 covered, 84 orbits | 107, 71 | 107, **45** |
| 8 | 246, 310 | 274, 277 | 274, **156** |
| 9 | 644, 1106 | 726, 1019 | 726, **542** |

The orbit count roughly halves at every length and the covered count does not
move by one row. The reason is structural rather than accidental: the almost
separate condition is itself dual-symmetric, so the dual maps seeded to seeded,
and the rule table already contains the mirror of every rule it contains, so it
maps orbit to orbit. The dual therefore identifies orbits pairwise and never
joins a covered one to an uncovered one.

**Worth knowing, and worth not repeating.** Halving the orbit count is real and
would be worth having if orbits were the expensive object; they are not, the
uncovered rows are. Do not reach for the dual again expecting coverage.

---

## E-021 — What can be done to a heavily overlapping run, in the interior
*2026-09-16* · **the pair is frozen, a run of three is not** → F-022, R-010

The experiment H-003 asked for, aimed where F-021 says to aim it. Each pattern
planted in the middle of A_13 at offset 4 -- four arrows of empty quiver on the
left, six on the right -- with `lnaMoves.localMutationSequences` enumerating
every admissible sequence at vertices within the margin, and the reached LNAs
reported by maximum overlap.

**The isolated pair, at four settings.**

| pattern | start overlap | mutations | margin | reached | any lower |
|---|---|---|---|---|---|
| `(1:3) (2:3)` | 2 | 3 | 3 | 8 | no |
| `(1:3) (2:3)` | 2 | 4 | 3 | 14 | no |
| `(1:3) (2:3)` | 2 | 5 | 3 | 22 | no |
| `(1:3) (2:3)` | 2 | 4 | 6 | 34 | no |
| `(1:4) (2:4)` | 3 | 3 | 3 | 17 | no |
| `(1:5) (2:5)` | 4 | 3 | 3 | 16 | no |
| `(1:3) (2:4)` | 2 | 3 | 3 | 16 | no (3 of them go **up** to 3) |
| `(1:4) (3:3)` | 2 | 3 | 3 | 16 | no (3 go up to 3) |

About a quarter of an hour in total, the depth-5 probe a third of it. Neither depth nor margin
is the dial: doubling the margin at four mutations reaches 34 LNAs instead of
14 and not one of them has a smaller overlap.

**The margin-6 row is stronger than it was written as, and the description was
wrong.** A margin of 6 around a pattern at arrows 5 to 8 of A_13 admits the
vertices 1 to 13 -- *every vertex of the quiver*, both ends included. So that
row is not a probe of the interior at all: it says that from `00003300000`,
**four mutations anywhere in A_13** reach 34 LNAs and none of them has a smaller
overlap. That is a claim about the LNA rather than about locality, and it is the
stronger one. It was recorded here as an interior probe with a wide margin,
which it was not. `probe.py --allow-ends` is how to ask that question on
purpose; without the flag the quiver is lengthened to keep the ends out of
reach, so an interior probe stays one.

**A third relation, and which third relations count.**

| pattern | overlapping run | three mutations |
|---|---|---|
| `(1:3) (2:3) (3:3)` | 3 | down to **0**, via `[6, 5, 6]` |
| `(1:3) (2:4) (3:4)` | 3 | down to **0** |
| `(1:4) (2:4) (4:3)` | 3 | down to **0** |
| `(1:4) (2:4) (3:4)` | 3 | down to 2, from 3 |
| `(1:2) (2:3) (3:3)` | 2 | 31 reached, none lower |
| `(1:3) (2:3) (4:2)` | 2 | 31 reached, none lower |
| `(1:3) (2:3) (5:2)` | 2 | 35 reached, none lower |

The parameter is the length of the run of relations linked by an overlap of two
or more, not the number of relations present: `(1:2) (2:3) (3:3)` has three
relations and is as frozen as the bare pair, because its first shares one arrow
and not two. The rewrites that dissolve a run of three were already in the
table, found at length 8 and in E-011 -- so nothing here is a new rule, and that
is the result. **Do not run a deeper interior search for a rule that pulls an
isolated pair apart**; four probes at three settings of depth and two of margin
say there is none to find, and F-022 says where the pair does come apart.

Reproduce with `lnaMoves.localMutationSequences(13, relLengths, lo, hi, steps,
margin)` on `lnaMoves.embedPattern(13, pattern, 4)`.

---

## E-020 — What the theorem and the move orbits reach, by relation overlap
*2026-09-16* · **the gap is exactly overlap two and above** → F-021

The measurement H-003 has been asking for since 2026-09-13, now that there is a
coordinate to make it in. Every LNA of a length partitioned into orbits under
the verified rules -- applied as rewrites on the relation lengths, with no
mutation computed, which F-017 licenses -- and an orbit called covered when it
contains one the quipu theorem names.

With the 123 floating rules:

| n | LNAs | overlap 0 | 1 | 2 | 3 | 4 | 5 | 6 |
|---|---|---|---|---|---|---|---|---|
| 6 | 42 | 16/16 | 18/18 | 1/7 | 0/1 | | | |
| 7 | 132 | 32/32 | 57/57 | 4/33 | 2/9 | 0/1 | | |
| 8 | 429 | 64/64 | 169/169 | 9/132 | 4/52 | 0/11 | 0/1 | |
| 9 | 1430 | 128/128 | 482/482 | 24/484 | 10/247 | 0/75 | 0/13 | 0/1 |

covered over total at each maximum overlap. Two readings, and both matter.
Everything at overlap 0 or 1 is covered, at every length -- which is the almost
separate set exactly, so the theorem's reach is not merely *mostly* the low
overlap rows, it is precisely them. And above the line the table reaches 34 rows
out of 820 at n = 9, none at all past overlap 3.

The leftovers' heavily overlapping runs, commonest first at n = 9: `(1:3) (2:3)`
391 times, `(1:4) (2:4)` 198, `(1:3) (2:4)` and `(1:4) (3:3)` 144 each. By the
longest run in the LNA, 434 of the 786 have nothing longer than a pair.

Seconds per length. `python overlaps.py 6 7 8 9 --cores`, and the same numbers
are pinned in `tests/test_overlap.py`.

---

## E-019 — Two more families, and whether a rule's inverse is free
*2026-09-15* · **two families confirmed, the inverse shortcut refuted** → F-020

Acting on F-020's own lesson rather than raising the search bound.

**The families.** Two candidates read straight off consecutive window widths in
the enlarged table, then verified at three lengths each with `verifyMove`:

| family | d | result |
|---|---|---|
| `(0:2) (2:2)` → `(1:2) (d+2:2)` via `[-3, -5, …]` | 1–6 | 8 confirmations each, no failures |
| `(1:2) (4:2)` → `(0:2) (d+4:2)` via `[2, -7, …]` | 1–5 | 8 confirmations each, no failures |

Discovery had found d = 1 and 2 of each; d = 3 needs four mutations and d = 6
needs seven, so the rest were out of reach of any search run so far. Minutes to
check, against the hours a four-mutation run costs. Both are generated now.

**The inverse shortcut, and it does not hold.** Family A's listed left slide is
exactly its right slide with the sequence reversed, each vertex negated, and each
then moved one step toward zero — which looked like it might be a property of the
window's numbering and so give every rule's inverse for nothing. Applied to all
96 listed rules and verified:

| sequence | inverts | fails | inverse leaves the window |
|---|---|---|---|
| all one direction | 12 | 20 | 28 |
| mixed directions | 0 | 5 | 31 |

So **12 of 96**. The transform works for the slide families because a slide's
sequence is a single uniform run; it is not a general fact about the table, and
the spreading pair -- whose sequence mixes a right mutation with left ones -- is
the counterexample closest to hand. Do not try it again.

---

## E-018 — How far the gentle condition reaches
*2026-09-15* · **one class, the hereditary one** → F-019, R-008

Idea 22's premise, checked before implementing anything.

Every LNA of lengths 5 to 9 tested for `all(arrows in (0, 2))`, then grouped by
the class the classification puts it in:

| n | gentle LNAs | 2^(n-2) | classes containing one |
|---|---|---|---|
| 5 | 8 | 8 | `P^(0)_(0,4)` only |
| 6 | 16 | 16 | `P^(0)_(0,5)` only |
| 7 | 32 | 32 | `P^(0)_(0,6)` only |
| 8 | 64 | 64 | `P^(0)_(0,7)` only |
| 9 | 128 | 128 | `P^(0)_(0,8)` only |

So every gentle LNA is in the class of the path algebra of A_n, and the other 21
classes at n = 9 contain none -- including both members of the cospectral pair,
which have 18 members each and not one gentle among them. Seconds to run, against
the days an AAG implementation would have taken.

The reason is a theorem, not a coincidence: all relations of length 2 implies
almost separate relations, and operation 2 of `cor:EquivNakayamaAlgebras` drops
such a relation without changing the class, so dropping them all leaves the
hereditary algebra. Pinned for n = 4 to 10 in
`test_every_gentle_lna_is_the_hereditary_one`.

Also established while looking: `WebSearch` reaches the literature from the
session sandbox even though `curl` and `WebFetch` to arxiv.org are refused by the
egress proxy. Enough to find and identify a paper, not to read one.

---

## E-017 — n = 9 on the corrected engine
*2026-09-15* · **22 classes, then 20** → F-018

`classify.py 9` on the engine of F-015 with the gate of F-016, default depths
(`--depth 6 --resolve-depth 6`). About 90 minutes.

The run placed all 1430 rows and left nothing a candidate, but at **22** classes:
18 quipus plus `C(2,3,5)` (46 LNAs), `C(2,2,6)` (13), `C(2,4,4)` (8) and one not
piecewise hereditary. It reported three groups "proved distinct despite sharing a
Coxeter polynomial", two of which were `C(2,3,5)` against `P^(5)_(1,2)` and
`C(2,2,6)` against `P^(1,1)_(1,3,1)`.

**Diagnosis, in this order.**

1. The `C(...)` names come from `canonicalWeightType`, which reads them off the
   class' Coxeter polynomial — so they cannot separate two classes that share
   one. Circular.
2. A direct probe: iterative deepening from every member of each of the two
   classes, and from every member's relation dual, reporting every foreign class
   reached. Both merged **at depth 2**, from the first member tried and from its
   dual as well. Seconds, against the 90 minutes of the run.
3. (2,3,5) and (2,2,6) are domestic weight types, and their extended Dynkin trees
   are `P^(5)_(1,2)` and `P^(1,1)_(1,3,1)` — the two classes they were separated
   from. Computed, not asserted.

**Re-run of the post-search half only** (the rows were sound; only the merge step
was wrong), on the same table: both merged at the first depth tried, then
`3033030` certified not piecewise hereditary and `3345000` named tubular
`C(2,4,4)`. **1430 LNAs, 20 classes, 0 candidates, 1 separated** — the separated
group being the cospectral pair of F-010, exactly F-011. Under a minute.

**Then re-run whole, from scratch, on the fixed pipeline: the same 20**, with the
same sizes class for class. The naming order is visible in the log -- the theorem
names 18 classes, `resolveMergeCandidates` then merges 11 away (`2233030` into
`P^(1,1)_(1,3,1)` and `2334400` into `P^(5)_(1,2)` among them, both at depth 6),
and only then do the fallbacks name what is left: `3033030` not piecewise
hereditary by Proposition A9, `3345000` the tubular `C(2,4,4)`. One separated
group, the cospectral pair of F-010. About 35 minutes, 10 of them the search.

---

## E-016 — Are the move rules local?
*2026-09-15* · **yes, both halves** → F-017

H-009's own caveat, checked before anything else was built on it.

1. **Applicability.** `matchesAt` against a predicate reading only the window's
   cells plus one bit (a relation covering the window's first arrow having
   started earlier), over every rule in `VERIFIED_MOVES` x every admissible LNA
   x every window position:

   | n | comparisons | matches | disagreements |
   |---|---|---|---|
   | 5, 6, 7 | 67,712 | 150 | 0 |
   | 8, 9 | 924,352 | 1084 | 0 |

2. **Legality.** The whole table re-verified where each rule fits: **1218
   confirmations, zero failures** -- every match is an admissible sequence
   landing on the predicted LNA with the Coxeter polynomial kept.

Cheap: seconds for lengths 5 to 7, a couple of minutes for 8 and 9, and about
four minutes for the legality half. Rows 1 and 2 are tests now
(`test_whether_a_move_applies_is_a_local_condition`,
`test_each_rule_holds_wherever_it_applies`), so **do not repeat them by hand**.

The result that was not the question: the state has to be the **arrow** row, not
the vertex row -- see F-017. Anyone starting the CA literature sweep should start
there rather than from `relLengths`.

---

## E-015 — Every mutation the loosened gate newly allows
*2026-09-15* · **280 of them, all Coxeter-preserving** → F-016

Before switching the search's gate from the strict reading to the paper's
criterion, every mutation the switch would newly allow was enumerated and
checked. Walking out of every LNA of the length, at every vertex of every quiver
reached, comparing the old gate against the new one and computing the Coxeter
polynomial wherever they disagreed:

| n | depth | allowed by both | newly allowed | Coxeter moved | new gate narrower |
|---|---|---|---|---|---|
| 5 | 3 | 304 | 22 | 0 | 0 |
| 6 | 3 | 1450 | 138 | 0 | 0 |
| 7 | 2 | 1938 | 120 | 0 | 0 |

The last column matters as much as the others: a criterion that was *narrower*
anywhere would have meant the switch loses a mutation the published runs used,
and it never is.

Then the classifications, which are the acceptance test: n = 6, 7 and 8 all give
the same classes with the same sizes as before, and n = 7 dropped from 38
seconds to 20.

The old criterion is kept in `tests/test_procedure.py` as `strictlyMutable`,
which is what makes the comparison re-runnable; the first two rows are a test
now. **Do not repeat the n = 7 row** — about four minutes, and it says the same
thing as the other two.

---

## E-014 — The procedure on coefficients, against the one it replaced
*2026-09-14* · **agreement everywhere but two cases, which are R-007** → F-015

Five runs, all gated on `mutationIsPossibleAtVertex` so both implementations walk
the same mutations:

1. **One mutation, every admissible vertex, every LNA of n = 4..8.** 45 + 126 +
   462 + 1716 = 2349 comparisons, **zero** differences. Minutes.
2. **Depth-3 walks, n = 5 and 6.** 1446 and 7496 step comparisons, **zero**
   differences.
3. **Depth-3 walks, n = 7.** 37470 step comparisons, **2** differences, both
   after three mutations, both a relation the old implementation did not
   produce. These are the whole of R-007.
4. **The exact cleanup on the old steps' output**, n = 5 and 6 at depth 3 and
   n = 7 at depth 2: 1446 + 7496 + 4710 = 13652 comparisons, **zero**
   differences. Worth having separately, because it says the disagreement is in
   step 7 and not in the cleanup.
5. **Coefficients against the guess**, over every quiver within depth 3 of every
   LNA of n = 5 and 6: 1239 Cartan matrices, **zero** differences.

**A mixed engine is not an option, and this is how that was learned.** Running
the old steps 1-7 with the exact cleanup passed run 4 above and then reached
*two* different hereditary forms from `A_6` `3030` at depth 7 — a degree-4 tree
alongside `P^(1,1)_(1,0,1)`, which cannot both be one class. The exact cleanup
expects the relations step 7 produces; with step 7's output missing a relation it
cuts the wrong generators. Use one engine or the other, whole.

**Timings**, n = 7 over the 462 admissible single mutations: procedure 0.26 s
against 0.94 s, admissibility 0.14 s against 1.74 s. The exact versions are
3.6x and 12x *faster*.

**Do not repeat runs 1, 2, 4 and 5** — they are `tests/test_procedure.py` now.
Run 3 at n = 7 depth 3 takes about eight minutes and is worth re-running only if
step 7 changes.

---

## E-013 — Audit of the quipu symmetry, after R-006 was challenged
*2026-09-14* · **no defect found** → F-014

Four runs, in increasing cost:

1. **Canonicalisation against `networkx.is_isomorphic`**, over every quipu
   parameter pair of orders 3–11 (12 names at order 3 up to 28656 at order 11).
   Same canonical parameters iff isomorphic graphs, both directions, zero
   exceptions. Seconds.
2. **The paper's class-preserving operations against the quipu fibres**, over
   every LNA of lengths 4–10 with almost separate relations and no length-2
   relation. Orbits equal fibres exactly at every length; largest orbit 8, the
   paper's bound. Seconds. Now `tests/test_quipu_symmetry.py`.
3. **Tree enumeration against parameter enumeration.** The old
   `generateAllQuipus` (enumerate non-isomorphic trees, test the degrees) and
   `quipuForms.allQuipusOfOrder` (enumerate the P^(m)_(k) parameters,
   canonicalise) agree on the counts for orders 4–12, and no tree the first
   accepts is rejected by `quipuForms.isQuipu`. The old function only tested the
   "degree-3 vertices lie on one path" condition when there were more than three
   of them, which looked like a hole — but three branch vertices in a tree of
   maximum degree 3 always do lie on one path, since a path through two of them
   passes through the third, so four is the smallest number that can fail.

   Kept, since it is a genuinely independent route: it is now
   `quipuForms.quipusByTreeEnumeration`, with the degree test written out as
   `isQuipuByDegrees`, and the agreement is a test rather than a note here.
4. **Hereditary form by mutation search**, from all four long-relation members of
   `P^(1,4)_(1,0,1)` (`0003030`, `3030000`, `3060000`, `6000030`) and both of
   `P^(1,2)_(1,1,2)` (`0400030`, `3004000`), at depth 6, plus iterative
   deepening 2–6 from `3060000` and `3004000`. **Nothing reached** — no
   relation-free quiver from any of them. Tens of minutes.

Run 4 is the one that would have been independent of `thm:QuipuToAn`, and it is
simply out of range here, the same way `A_{7,(2,4)}^{(3,3)}` is (see the test
`test_the_theorem_answers_where_the_search_gives_up`). **Do not repeat it at
depth 6 or less.** Depth 7+ at n = 9 was not attempted and is expected to be
hours; the cheaper route to an independent check is a derived invariant computed
from the algebra, not a deeper search.

---

## E-012 — Pair slide at relation lengths 2 to 7
*2026-09-14* · **confirmed a family**

`lnaMoves.verifyMove` on the pair-slide rewrite for each `l`, both directions,
over lengths `l+3 .. l+6`. 22 confirmations per direction per length, zero
failures throughout. → F-013, confirming H-001.

Seconds to run. Should have been the first thing tried after finding the rule at
`l = 3`.

---

## E-011 — Interior discovery, three mutations
*2026-09-14, concluded 2026-09-15* · **44 rules, and 30 false ones caught** → F-020, R-009

`lnaMoves.discoverLocalMoves`, 26 patterns of up to 3 relations spanning ≤ 5
arrows, planted at offset 4 in A_13 and offset 5 in A_14, `maxSteps=3`,
`margin=3`. Re-run as

    python discover.py --jobs 2

after the original `interior.py` turned out never to have been committed.

**Discovery.** 52 searches, 315 s on two cores. 336 rewrites described, **166
recurring across both embeddings**, 134 of them not already in the table.

**Verification, first attempt — wrong, and instructively so.** All 134 checked at
the fixed lengths 7 to 10, which E-010 had used: 74 passed. But the lengths have
to follow the window, and a window of 9 arrows fits in A_10 at exactly one
position, flush against both ends. Each window-9 rule therefore got one
confirmation from one length.

**Verification, redone per rule at `width + 1 .. width + 4`.** 44 survive; **all
30 window-9 rules fail at length 11**, where the window can sit clear of the
ends — wrong rules, not thin ones. R-009.

| window | rules | lengths checked | confirmations |
|---|---|---|---|
| 5 | 2 | 6, 7, 8, 9 | 22 |
| 6 | 16 | 7, 8, 9, 10 | 22 |
| 7 | 18 | 8, 9 (+11, 12) | 3 (+14, 42) |
| 8 | 8 | 9, 10 (+11, 12) | 3 (+2, 8) |
| 9 | 0 | 10, 11 | **all 30 failed at 11** |

The window-7 and window-8 survivors were then checked at lengths 11 and 12 as
well, since two lengths is the minimum that rules out an end effect and those had
only two: **52 checks, no failures** (14 and 42 confirmations at 11 and 12 for a
window of 7; 2 and 8 for a window of 8). All 44 are in `VERIFIED_MOVES` now,
taking the listed table from 52 rules to 96 and the table with families from 64
to 116.

**And the rule that mattered was not one of the 44.** Among them,
`(0:2) -> (3:2)` via three left mutations, next to E-010's one- and two-mutation
versions, is the third member of a family whose `d`-th member needs `d`
mutations — so discovery at any bounded depth sees only an initial segment of it.
Generating the family instead gives every member: F-020, and H-008 confirmed.
That is the return on this run, more than the 44.

Cost: roughly 30 s per (pattern, embedding) at `maxSteps=3`; the re-verification
is the expensive half, since a window of 8 wants length 12 and its 58786 LNAs.
Tests H-007, and H-007 bit back.

---

## E-010 — Whole-quiver discovery at length 8
*2026-09-13* · **34 rules**

`discoverMoves([8], maxSteps=2)`: 101 candidates, 85 not already known, 34
verified. All of window 6 — the width that first has room to sit clear of both
ends at that length.

Each was confirmed only 3 times at lengths 7–8, which is thin, so all 34 were
**re-verified over lengths 7 to 10**: all survived, 22 confirmations each. Keep
doing this for wide rules found at short lengths.

---

## E-009 — Whole-quiver discovery at length 7, three mutations
*2026-09-13* · **2 rules** — poor yield

`discoverMoves([7], maxSteps=3)`: 61 candidates, 45 new, **2** verified.

The yield is low because `describeLink` only admits a *local* rewrite — one whose
window contains every relation it touches — and at length 7 a three-mutation
sequence usually disturbs the whole quiver, so nothing recurs across positions.
This is the experiment that motivated interior embedding (H-007). **Do not repeat
at this length.**

---

## E-008 — Classification of n = 10
*2026-09-13, updated 2026-09-14* · **unfinished — resume it**

`classifyLength(10)`, several attempts, none yet complete. Furthest reached:
about 1900 of 4862 rows.

**Long runs do not survive.** Three separate causes, all worth knowing:

1. two attempts were killed by over-broad `pkill -f` patterns issued by the
   session itself — a pattern that also matches the shell issuing it kills the
   shell, and anything sharing its process group;
2. one died under `setsid` when the machine went away between sittings;
3. n = 10 takes hours, so any of the above is likely to happen at least once.

**So: resume rather than restart.** The table is written after every class
searched, and `classify.py --resume` continues from the existing CSV:

    python classify.py 10 --resume

Before assuming a long job is still running, check `ps` — a stalled row count
looks the same as a dead process.

---

## E-007 — Certificate propagation by vertex deletion
*2026-09-13* · **0 / 0 / 1 / 24 / 308**

`notPiecewiseHereditaryByDeletion` over every LNA of lengths 4 to 11 → F-012.
The zero below length 9 is the correctness check, not an absence of result.

---

## E-006 — Cospectral quipu enumeration to order 13
*2026-09-13* · **the collision map**

`quipuForms.cospectralQuipuGroups(n)` for n = 4..13, cross-checked against equal
Coxeter polynomials computed through each algebra's Cartan matrix for n = 4..11.
The two agree exactly. → F-010.

Seconds to run, no mutation search involved. `python classify.py <n> --collisions`.

---

## E-005 — Orbit verification under the move table
*2026-09-13* · **clean**

Every LNA of lengths 5 to 9: compute its orbit under the verified moves, apply
each recorded mutation sequence to check it reaches the class it claims, and check
the Coxeter polynomial is constant on the orbit. 1764 orbit members, zero
failures.

Run **before** trusting any change to the rule table — it is what caught R-005.

---

## E-004 — Reduction preserves the Cartan matrix
*2026-09-13* · **clean, after R-003**

Every legal mutation of depth ≤ 3 out of every LNA of lengths 5 to 8: 38095
reductions, zero changes. Exact and heuristic Cartan matrices agree throughout.
→ F-008.

First run gave 9 apparent failures; all were R-003, not the reduction.

---

## E-003 — Exact against heuristic Cartan matrix
*2026-09-13* · **agree everywhere tested**

All 624 LNAs of length ≤ 8, and all 8101 quivers reached by walking every legal
mutation of depth ≤ 3 out of all 188 LNAs of lengths 5 to 7. No disagreement, so
no published Coxeter polynomial moves. The shapes where the two models differ
(F-004) have not turned up in an LNA search.

---

## E-002 — Classifications of n = 5 to 9
*2026-09-12 – 2026-09-13* · **match the published table**

| n | LNAs | classes | time |
|---|---|---|---|
| 6 | 42 | 4 | ~13 s |
| 7 | 132 | 6 | ~37 s |
| 8 | 429 | 11 | ~4 min |
| 9 | 1430 | 20 | ~56 min |

n = 6, 7, 8 match arXiv:2305.06642 exactly. n = 9 → F-011. Lengths 6–8 are pinned
as `slow` tests.

---

## E-001 — Reproducing the published n ≤ 8 classification
*2026-09-12* · **the baseline**

The first cross-check of the restored code against the papers: relation-set counts
against the Catalan numbers, the worked example of arXiv:2112.08129 step by step,
Coxeter polynomials of A_n and D_n, and the class membership of the n ≤ 8 table.
Everything agreed once F-001 was fixed.
