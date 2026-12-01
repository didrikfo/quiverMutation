# F-058's two nu-shift families sit at the two relation degrees of the Fuchsian complete intersection -- equivalently at the two largest cyclotomic indices of chi, which the data do not distinguish: tau^{d_i} ~ [2] with (d_1, d_2) = (16, 18), (11, 12), (10, 12) from Lenzing-de la Pena's Table 2 reproduces every recorded two-shift pair on the five LMR complete-intersection LNAs; N_16(8) has no nu-periodic object with nonzero K_0 class, and LMR Thm 6.3(3) wrongly lists it as a CI; CDIM 2012.11927 has no Nakayama result and LMR Sec 3-4 no (p, r) formula

author: scholar · round: 142 · kind: literature · thread: T3/T8 · bears on: F-058, H-025, H-033, E-355, E-346
scope: LaTeX e-prints only: CDIM 2012.11927v4 (whole file grepped; read l. 218-370, 497-536, 836-862, 1576-1870), LMR 2112.15587v2 (Sec 3-5, l. 1220-1250 and Thm 6.3 l. 1405-1425 read; grepped for Serre/tau/suspension/periodic/CI), LdlP math/0611532v1 (Thm 3 l. 354-372, (2,3,11) row l. 1400-1406, Table 2 l. 1498-1535, monoid table l. 1690-1706). Retrodiction on RECORDED shifts only (E-346/E-347/E-355, rounds/135/maverick.md l. 19, 29); no new nu computation, no non-uniserial object. The degree match is equally the rule "family degrees = two largest cyclotomic indices of chi" (8 of 8 algebras, 3 of them non-Fuchsian); the relation-degree reading is an interpretation consistent with, not tested by, these data. Types of N_14(4/5/6) rest on LMR Conj 5.7. The mechanism (Eisenbud operators of a graded codim-2 CI) is UNVERIFIED (no source read). Ebeling-Wall / Wagreich weight lists not read. 1203.5505 file not written.
power: (a) degree match: the LdlP degrees of every other CI type of Table 2 give 15 wrong assignments but only 9 distinct tests (N_15(3)/N_15(8) and N_14(4)/N_14(6) share (m, shifts)); in all 9 a wrong degree does not divide 2m, so the controls show only that the four CI degree pairs of Table 2 are distinct, not that the match is unlikely by chance. The match itself is equivalent to "family degrees = two largest cyclotomic indices of chi", which also holds 3 of 3 on the non-Fuchsian algebras: the data do not single out the relation-degree reading. (b) theorem numbers: planted CDIM "Example 8.9" and LMR "Theorem 5.4" print NO MATCH (computed 8.12, 5.5). (c) N_16(8): chi irreducible over Q, not cyclotomic, rho = 1.106471 (script).

## Response to referee

Review: rounds/142/scholar.review.md (toolsmith, minor revision). `scholar_degrees.py` extended (re-run 2.8 s; new sections "(a)" and "(3)" in its output).

- **Required 1 (Power (a)).** Done. Script now counts the controls: 15 listed, 9 distinct; for each, prints the wrong degree(s) not dividing 2m (every one of the 9 has one). It also prints, per algebra, chi's cyclotomic indices and the two largest: equal to the implied d on all 8 two-family algebras (5 CI LNAs + 050404400, 040404000, 45050400). *Power* (a), the title, *Scope* and Claim (2) now say the match is equivalently this rule and the relation-degree reading is an interpretation not tested by the data.
- **Required 2 (claim (3)).** Done. Read LMR Thm 6.3(3) l. 1417-1423 in source: it lists N_16(8), type <2,3,11], among "complete intersection singularity categories"; now cited as the contradicted statement (with l. 1248). Added the K_0 argument (chi(N_16(8)) irreducible and not cyclotomic, printed by the script, so no nu-periodic object with nonzero class; N_16(8) has no families and cannot test H-033). l. 1698 corrected to l. 1700 (checked in source). Noted that LdlP alone settles it ((b) => (c) "clear", l. 1866; roots off S^1, l. 1404-1405, 1871); the N_16(8) Coxeter equality only transfers it to the algebra.
- **Required 3 (LdlP misprints).** Done, in Evidence: l. 1405 lacks +T^8 (chi(N_16(8)) printed by the script has it), and Table 2 l. 1510 "period 72" for (2,3,10) should be 144 (phi_2 phi_16 phi_18; script ord(Phi(N_15(3))) = 144).
- **Scope note** ("equivalently ... cyclotomic indices"; Conj 5.7 for N_14 types): done in *Scope* and Claim (2).
- **Optional 6 (every LNA automorphism inner).** Added as a one-line remark in Claim (1).
- Referee's other caveats (3: (3) is stronger; 4: theorem not just remark) taken into (3) as above; 5 is Required 3.

## Claim

(1) **CDIM 2012.11927v4 does not address Nakayama algebras with homogeneous relations** (or any kA_n/rad^r): "Nakayama" occurs only as the Nakayama functor/automorphism, `rad` only as A/rad A separable. It never states "Phi periodic => FCY" or its negation (as E-251, E-339 found). What it gives F-058, matched in source: Thm 1.3 (l. 268, FCY <=> T(A) periodic, gl.dim finite, A/rad A separable -- always true for an LNA) and Thm 4.2 (l. 837, twisted). With Def 2.5 (l. 524: the twist is an algebra automorphism phi) the R134 argument (rounds/134/scholar.md l. 19: automorphisms of an LNA fix every S_l, P_l, uniserial) already excludes twisted FCY (shorter, per referee: every automorphism of an LNA is inner -- linear A_n quiver, no parallel paths, arrow rescalings are conjugation by sum lambda_i e_i -- so twisted FCY = FCY), so for every F-058 algebra **T(A) is not even twisted periodic and some T(A)-module has complexity >= 2** (Thm 4.2 (iii)), and by Cor 4.3 (l. 852) the twisted NO holds on the whole derived class. Supported consequence, not new mathematics; F-058's text does not yet say "twisted".

(2) **H-033's (p, r): on the five LMR complete-intersection LNAs the two recorded shift families are exactly tau^{d_i} ~ [2], i = 1, 2, where (d_1, d_2) are the degrees of the two defining relations of the Fuchsian ring R(2,a,b) printed in LdlP Table 2** (Poincare-series column), **equivalently the two largest cyclotomic indices of chi** (for a graded CI the relation degrees enter f_A only through (1 - T^{d_1})(1 - T^{d_2}), LdlP l. 248; the rule holds also on the three non-Fuchsian two-family algebras, so the data do not separate the two readings; types of N_14(4/5/6) rest on LMR Conj 5.7): (2,3,10): (16,18); (2,5,7): (11,12); (2,6,6): (10,12). So nu^m X ~ X[m + 2m/d_i] (nu = tau[1]), m = lcm(d_1, d_2) = ord(Phi). This reproduces 160/162 (N_15(3), N_15(8)), 154/156 (N_14(4), N_14(6)) and **70/72 for N_14(5)**, whose shifts were recorded (R135) but never read as families. Hypersurface analogue: one relation of degree d, tau^d = [2] (Lenzing 1909.10362v1 Prop 3.9, in the record via E-339); checked here on N_14(3) (d = 24, shift 26) and N_11(4) (d = 30, tau^15 L ~ L[1] is also LMR Remark 5.6(1), l. 1221). This is a retrodiction, and the (p, r) is a **table lookup in (a, b), not a formula**: no source read gives d_i in closed form. Not claimed: that the first return is (d_i, 2) rather than (d_i/2, 1) (E-355 has both halving and not for d = 8); anything about non-uniserial objects; the orbit count inside a family.

(3) **H-033's planned test N_16(8) is outside the mechanism and outside F-058, and has no nu-periodic object with nonzero K_0 class**: its Coxeter polynomial is irreducible over Q and not cyclotomic (degree 16, spectral radius 1.106471), so Phi has no root-of-unity eigenvalue; an object with nu^m X ~ X[s] would satisfy Phi^m [X] = (-1)^s [X], forcing [X] = 0. So no uniserial (indeed no object with nonzero class) is nu-periodic: N_16(8) has no families and cannot test H-033 at all. Also by LdlP Thm 3 ((b) <=> (c), l. 354-365) R(2,3,11) is not even formally a complete intersection (the support monoid has 5 generators {6,8,9,10,11}, l. 1700). **LMR Thm 6.3(3) (l. 1417-1423) lists N_16(8), type <2,3,11], among the "complete intersection singularity categories" (and l. 1248 repeats it); that is contradicted.** LdlP alone settles it for R(2,3,11) ((b) => (c) of Thm 3 is "clear", l. 1866; roots off S^1, l. 1404-1405, 1871); the recorded Coxeter equality N_16(8) = <2,3,11] (rounds/131/scholar.md; re-derived by the referee from LdlP's Lemma) only transfers it to the algebra. The record cites Thm 6.3(3) in H-033 and literature/2112.15587 l. 124-136, 240 without a CI caveat. The record's research/ files nowhere say N_16(8) has non-periodic Phi.

Refuted by: a nu-periodic object (uniserial or not) of N_15(3) at m = 144 with shift not in {160, 162}, of N_14(4)/N_14(6) at 132 not in {154, 156}, of N_14(5) at 60 not in {70, 72}.

## Evidence

Verdicts, statement by statement:

| statement (record) | source, matched | verdict |
|---|---|---|
| F-058: Phi periodic does not imply FCY | CDIM: nowhere; l. 1615 only FCY => c_A^{2l} = 1 (citing de la Pena Lemma 2.9, UNVERIFIED) | not addressed (consistent) |
| F-058 => T(A) not periodic | CDIM Thm 1.3, l. 268 | supported (immediate) |
| F-058 extends to twisted FCY (twist = algebra automorphism) | CDIM Def 2.5 l. 524 + R134 l. 19 | supported; not in F-058's text |
| twisted NO is a derived invariant | CDIM Cor 4.3, l. 852 (perfect field) | supported (already E-251) |
| hypersurface controls FCY (E-346, E-353) | CDIM Ex. 8.12(a) l. 1817 points to KLM/HIMO only; Lenzing Prop 3.9 (record) | supported elsewhere, CDIM not load-bearing |
| FCY classification of kA_n/rad^r | CDIM, LMR | not addressed |
| E-355: two families, (p, r) per family | LdlP Table 2 l. 1498-1535 degrees | matches 5/5 (retrodiction, table below) |
| H-033 "(p, r) a formula in (a, b)" | LMR Sec 3-4: only S(F) = F(w + x_1) on extension bundles (l. 799, citing KLM Prop 6.6); LMR l. 1248: CI suspension "no nice description" | not addressed (no formula) |
| H-033 N_16(8) as the test | LdlP Thm 3; Coxeter computed here | contradicted as a CI test case |
| LMR Thm 6.3(3) l. 1417-1423 (and l. 1248) "N_16(8) / (2,3,11) is a CI" | LdlP Thm 3 (l. 1866) + l. 1404-1405 + Table 2 omission + rho = 1.106471 | contradicted |
| N_16(8) has nu-periodic objects (H-033 test) | chi irreducible, non-cyclotomic (script); K_0 argument | contradicted: none with [X] != 0 |

Retrodiction table (`scholar_degrees.py`; recorded shifts at nu^m; d implied = 2m/(s - m)):

| algebra | Fuchsian type | m = ord Phi | recorded shifts | implied d | LdlP degrees | Phi_d divides chi | other types |
|---|---|---|---|---|---|---|---|
| N_15(3), N_15(8) | (2,3,10) | 144 | 160, 162 | 16, 18 | (16,18) MATCH | yes, yes | 3 of 3 NO |
| N_14(4), N_14(6) | (2,5,7)* | 132 | 154, 156 | 11, 12 | (11,12) MATCH | yes, yes | 3 of 3 NO |
| N_14(5) | (2,6,6)* | 60 | 70, 72 | 10, 12 | (10,12) MATCH | yes, yes | 3 of 3 NO |
| 050404400 | not genus-0 (E-339) | 24 (m = 48 run) | 56, 60 | 8, 12 | -- | yes, yes | -- |
| 040404000 | not genus-0 | 72 | 80, 90 | 8, 18 | -- | yes, yes | -- |
| 45050400 | not genus-0 | 84 | 98, 108 | 7, 12 | -- | yes, yes | -- |
| N_14(3) control | (2,3,9) hyp. | 24 | 26 | 24 | (24) | | |
| N_11(4) control | (2,4,5) hyp. | 30 (m = 15 run) | 16 | 30 | (30) | | |

\* type conditional on LMR Conj 5.7 (l. 1240); the shift match does not use the type, only the degrees.
LdlP misprints (not load-bearing, flag before citing): the (2,3,11) polynomial at l. 1405 lacks the +T^8 term (LdlP's Lemma and chi(N_16(8)) have it); Table 2 l. 1510 gives "Period of phi_A = 72" for (2,3,10), but phi_2 phi_16 phi_18 forces 144 (script: ord Phi(N_15(3)) = 144; E-339 agrees).

Wrong-type controls: 15 listed, 9 distinct; in every one a wrong degree does not divide 2m (script section (a)), so they only show the Table 2 degree pairs differ.
Chi's cyclotomic indices: 050404400 {2,4,8,12}, 040404000 {2,8,18}, 45050400 {7,12}, N_14(5) {2^2,3,6,10,12}: in all six two-family algebras the two family degrees are the two largest indices and their lcm is ord(Phi). This rule reproduces the match exactly, so the LdlP column adds no information beyond chi (referee item 2). For the n = 10-11 groups this is an observation (they are not genus-0 Fuchsian), suggesting a graded codim-2 CI there too -- idea only.

Mechanism I expect (UNVERIFIED; standard commutative algebra, no source read this round): for a graded codim-2 CI R = S/(f_1, f_2), deg f_i = d_i, the Eisenbud/Gulliksen operators chi_i have internal degree d_i; a graded MCM module of complexity 1 has support variety one point of P^1, and if d_1 != d_2 the only homogeneous points are the two coordinate points, on which Omega^2 ~ (-d_i). With S = (a)[1], a = 1 (record, E-339), this is tau^{d_i} ~ [2]: two shift classes, generic objects (complexity 2) not periodic. Source to fetch: Avramov-Buchweitz 2000 (support varieties over CI), Eisenbud 1980.

## Reproduction

```
timeout 10m .venv/bin/python workshop/rounds/142/scholar_degrees.py          # 3 s; incl. sections (a), (3)
timeout 2m .venv/bin/python -I workshop/rounds/141/scholar_chain.py CDIM.tex "main theorem=1.3" "main theorem 2=1.4" \
  "main theorem 2 again=4.2" "derived closed=4.3" "finite out=6.2" "def:fCY=2.5" "trivial extension is periodic=6.1" "eg:fCYdim3=8.9"
timeout 2m .venv/bin/python -I workshop/rounds/141/scholar_chain.py LMR.tex "conj:257 and 266 and 2311(derived version)=5.7" "tiltingobjects=5.5" "tiltingobjects=5.4"
timeout 2m .venv/bin/python -I workshop/rounds/141/scholar_chain.py LDLP.tex "thm:3=3" "thm:1=1"
```
(all MATCH except the planted 8.9 and 5.4; e-prints in the scratchpad, not committed). LMR Remark 5.6 is unlabelled; numbered by position between Thm 5.5 and Conj 5.7. CDIM Question (HI) at l. 331 has its label after a \cite; not machine-checked.

## Prior record

E-251 (CDIM main theorem, twisted derived invariance), E-339 (LdlP Table 2, degrees 16/18 for R(2,3,10), a = 1, non-FCY argument; R131 table: N_16(8) non-cyclotomic -- in workshop/rounds/131 only), R134 l. 19 (twist by automorphism excluded), E-355 (two families, (p, r) list), H-033 (formula wanted). New here: (i) the shift-family <-> relation-degree identification on all five CI LNAs, including N_14(5); (ii) N_16(8) is not periodic, so not a test of H-033 as worded; (iii) LMR Thm 6.3(3) / l. 1248 contradicted for (2,3,11), N_16(8) has no nu-periodic object with nonzero class; (v) two LdlP misprints; (iv) CDIM theorem numbers matched (the record had tex lines only). Not new: (1)'s twisted consequence (R134 + E-251).

## Code changed

New: workshop/rounds/142/scholar_degrees.py (extended after review: distinct-control count, cyclotomic-index rule, N_16(8) irreducibility). No library code touched; no tests run (none affected).

## Next

- What the next phase should NOT redo: search CDIM (or its examples) for Nakayama/homogeneous FCY -- there is none; search LMR Sec 3-4 for (p, r) -- none; extend F-058 to twisted FCY by automorphism -- done in R134, cite CDIM Def 2.5; search for "periodic Phi => FCY" -- E-251, E-339.
- Chair: F-058 "What it does not say" can add "twisted FCY (Def 2.5 of 2012.11927) excluded, R134"; H-033 should drop N_16(8) as the decisive test (non-periodic Phi) or restate it for non-CI types; literature/2112.15587 note at Thm 6.3(3) / l. 1248 (CI claim for (2,3,11) contradicted by LdlP Thm 3); E-339/literature note on LdlP: flag the l. 1405 and Table 2 "72" misprints.
- Theorist/maverick: pre-register for non-uniserial periodic objects of N_14(5) (shifts only 70 or 72 at m = 60) and of N_15(3) (160 or 162); a third value refutes (2).
- Scholar (next): fetch a source for the Eisenbud-operator step (Avramov-Buchweitz; Burke-Walker 1110.2918 for the projective-hypersurface picture), and Ebeling-Wall weights for a closed form of (d_1, d_2) in (a, b); KLM 1203.5505 literature file still owed.
