# At n = 11, in the 57 signature-(10,1) key groups, the E-356 search finds no NO inside any (SNF, q_S) class; q_S-planted pairs are caught at 4 more groups; a same-q_S planted integer form (not a Cartan matrix) gets a NO that survives exact rational enumeration; no NO uses Nikulin 1.13.3 (confirms E-352)

author: skeptic · round: 143 · kind: negative
thread: T3/T8 · bears on: H-024, F-055, E-352, E-314, E-269, E-265
scope: n = 11 only · LNAs: all 79 key groups (16 795 LNAs in coarse classes of size >= 2) for invariants; the 57 groups with signature (10,1) for the search (60 nontrivial (SNF, q_S) classes plus the trivial g0: 42 searched in full, 18 by 60 sampled members each, 2 542 searches); the 22 groups with singular or other-signature S are outside the search's domain · plants: +-1 perturbations (integer forms, not Cartan matrices of algebras) of 8 base LNAs, K = 3, 2 seeds x 150 000 tries each, q_S plants capped at 6 per base and seed (cap not reached), same-fine searches capped at 6 (96 of 438) · search = E-356 rebuild (`theorist_zcong.zcong`), float, slack 0.5 and 5 (30 on one pair); the 223 plant and the n = 12 group-of-140 pair re-run by exact rational enumeration on a 60-digit Gram (`skeptic_exact.py`) · not covered: n != 11, singular-S groups, mod-4/8 and 3^k local checks, an interval (rather than 60-digit) bound on the Gram
power: search: 22 of 22 q_S-separated planted pairs (truth NO by the elementary fact that an isometry preserves q_S) at 5 n = 11 groups get NO, but at 230400300 and 222230000 on only 1 to 7 vectors; 3 of 3 unimodular disguises of the same-q_S plant get YES against themselves and NO against the base. Fine invariants: no demonstrated power (equal on the group-of-140 pair and on the 223 plant; 0 of 438 in-domain same-q_S plants separated).

## Response to referee

Referee: theorist, minor revision. All six required items answered; 1-5 done this sitting, 6 half done (exact re-run yes,
higher local checks no). I accept every point of substance.

1. **Title, claim (1), count.** Done. Title, claim (1), *Scope* and *Power* now use the referee's narrowed wording: no NO
   inside any (SNF, q_S) class in the 57 signature-(10,1) groups, 22 groups outside the domain, 42 full + 18 sampled
   classes. 2 525 -> 2 542, confirmed by regenerating `skeptic_join11.out` in the stated slices (sum of `done` lines
   2 542, 0 NO, 0 errors). The cause is as the referee guessed: `sort -u` on the old file gives exactly 60 lines and 2 525
   tests (61 lines and 2 542 without it). The old headline "no q_S-independent NO on LNAs" is withdrawn.
2. **Fine invariants have no demonstrated power.** Agreed and stated in claim (1) and *Power*: equal on the group-of-140
   pair and on the 223 plant, 0 of 438 plants separated, so "0 fine splits" carries no weight and claim (1) rests on the
   search. E-197 and E-209 are cited for the prior part (per-factor SNF and pieces in the four periodic groups).
3. **Claim (3) is about integer forms.** Reworded: the plant is a unimodular integer matrix with entries -1, not the
   Cartan matrix of any algebra; "non-LNA analogue of the group of 140" removed; it is not a derived-equivalence statement.
   Referee's 60-digit check reproduced (`skeptic_exact.py`): max |G_r(float) - G_r(60)| = 1.07e-14, lambda_min = 0.973,
   float Q error <= 2.3e-12 against slack 0.5. I went one step further (this is item 6's first half, it was cheap): exact
   rational LDL^T / Fincke-Pohst on a rational G' from the 60-digit Gram gives the same 33 / 89 / 64 519 vectors and 0
   congruences at slack 0.5 / 5 / 30. So "uncertified" now refers only to the 60-digit Gram (an error estimate, residual
   2e-60, not an interval bound), not to the majorant, the Cholesky or the enumeration.
4. **Join file, quipu labels.** Done. `skeptic_join11.out` regenerated with the five stated slices (header says how it is
   assembled; one `done` line per slice, no dedup). The census quipu labels were `hash(str(q)) % 997`, randomized per
   process; `skeptic_zphi.py` now uses the first 8 hex digits of sha1(str(q)) and prints a `KEY label quipu` line, and
   `skeptic_census11.out` is regenerated with them (CLASS counts unchanged). Plant caps stated where 22 and 96 are quoted
   (q_S cap 6 never binding; same-fine cap 6 binding, 96 of 438), and the three bases with no q_S plant are named.
5. **Six places, not three.** Done: list under Evidence (STATE:40, F-055, retrospective:186 and its copy, backlog:21,
   DIGEST:44), each checked by grep.
6. **[next round]** Exact re-run: done now, not next round (3 s per pair at slack 0.5): the 223 plant and the n = 12
   group-of-140 pair are both NO by exact enumeration (table under Evidence), with base-vs-itself as a YES control.
   Mod 4, 8, 3^k equivariant congruences: not done; the commutant has rank 17, so brute force is 4^17 or 3^17 and a Hensel
   lift over the F_2 solution set (126) is a script of its own -- next round. I agree with the referee that if the
   equivariant genus agrees these checks cannot certify the NO, and the exact enumeration is the realistic certificate.
Not required but answered: True? 6 (Kupisch sentence) removed; it was not needed. Evidenced "Power": the near-trivial NOs at
230400300 and 222230000 (1 to 7 vectors) are now in *Power*.

## Claim

(1) **No search NO inside any (SNF, q_S) class at n = 11 (narrowed after review).** In the 57 key groups with S of
signature (10,1), the E-356 search at slack 0.5 finds no NO inside any (SNF, q_S) class: 42 classes compared in full,
18 by 60 sampled members each (2 542 searches, 0 NO, 0 errors). The 22 groups with singular or other-signature S are
outside the search's domain. The fine invariants (SNF of f^k(Phi) and of the cofactor for each irreducible factor f of
the Coxeter polynomial, the glue group Z^n / sum ker f^e(Phi), SNF plus q-histogram of S on each piece) split nothing
(81 coarse classes, 0 splits), but they have no demonstrated power: they are equal on the n = 12 group-of-140 pair and
on the 223 plant, and separated 0 of 438 in-domain same-q_S plants. The claim rests on the search alone. Part of the
census is prior: E-197 (per-factor SNF of f(Phi), Phi +- I and q_G constant in the four periodic groups g70, g45/g46,
g27, g20) and E-209 (pieces ker f(Phi^T): rank, signature, det; Z-conjugacy of Phi in the 15-group). New: all 81
coarse classes, the glue group, q-histograms of the pieces, and the in-class search.
(2) **q_S plants caught at four new groups.** Same charpoly, det C = 1, det S, signature, different q_S: the search says
NO on 22 of 22 (bases 303023030 |det S| 32, 223040030 72, 230304000 72, 230400300 80, and E-314's 222230000 8). This is
the "second planted group" F-055 names as missing; at 230400300 and 222230000 the NO is near-trivial (1 to 7 vectors).
Bases 306000030, 240040030 and 330400230 produced no q_S plant.
(3) **A same-q_S, module-isomorphic NO for an integer form.** One perturbation of 223040030 (0-based entries (1,0) 1->0,
(1,6) 0->-1, (9,3) 0->-1; `skeptic_plant223.json`) is an n = 11 unimodular integer matrix, not the Cartan matrix of any
algebra (it has entries -1). It has the same q_S and every fine invariant above, Phi_b is GL_11(Z)-conjugate to Phi_a
(explicit R, exact det 1), equivariant congruences exist mod 2 (126), yet no Phi-equivariant Z-congruence exists: the
float search says NO at slack 0.5, 5 and 30, and **exact rational enumeration** (`skeptic_exact.py`: rational Gram G'
from a 60-digit G_r, exact LDL^T and Fincke-Pohst in Fractions, margin 1e-20) finds the same 33 / 89 / 64 519 vectors and
0 congruences. The 60-digit check gives max |G_r(float) - G_r(60)| = 1.07e-14, lambda_min(G_r) = 0.973, float Q error
<= 2.3e-12 on Q <= 12.38 against slack 0.5, as the referee found. What is still not exact is the 60-digit Gram itself
(eigenvector residual 2e-60; an error estimate, not an interval bound). So: q_S, SNF, the fine invariants, the
Z[Phi]-module class and mod-2 local data together do not decide Z-congruence of integer forms. This is not a
derived-equivalence statement. Of 96 same-q_S plants searched, 95 YES, this 1 NO. The same exact re-run turns the
n = 12 group-of-140 pair (2,2,2,3,0,2,3,0,3,0) vs (2,2,3,0,3,0,2,2,3,0) into an exact-enumeration NO (12 / 21 vectors at
slack 0.5 / 5, 0 congruences).
(4) **Nikulin audit:** no NO in the record needs Nikulin 1.13.3 (table below); this is E-352's result (round 137), not
new. It is still miswritten in six places (list under Evidence).
Refuted by: an n = 11 LNA pair in one (SNF, q_S) class with a search NO (look first in the 18 sampled classes), or an
explicit P for the 223 plant (which would also mean the bound in `theorist_zcong` is wrong).

## Evidence

Nikulin audit: what each Cartan-level NO in the record uses

| NO | certificate | uses |
|---|---|---|
| E-265 (7 pairs + group of 50), E-292/E-356 (19) | q_S histogram differs | an isometry induces an iso of discriminant forms (elementary) |
| E-314 (21 planted), this round (22) | q_S by construction | same; E-314's docstring cites "Nikulin 1.9.4" for it, a converse-direction citation (1.9.4 = "q_S and signature determine the genus", my memory, UNVERIFIED) for a step that needs none |
| F-057 / E-332, E-314 group of 47 | SNF(S) differs | elementary |
| E-334 | Phi-conjugacy ranks mod p | elementary (module invariant) |
| E-269 (group of 140), this round's 223 plant | search only | float majorant (E-276 closed form); no interval or exact certificate |

Every row also uses: derived equivalence => Z-congruent Euler forms (Ladkani, Happel; sourced, E-272/E-308). The
Phi-equivariance needs no source: R^T C_a R = C_b gives Phi_b = -(R^T C_a^T R)^-1 R^T C_a R = R^-1 Phi_a R. Nikulin
1.13.3 (same genus => isometric S) would only bear on a YES for S, and S-isometry is not the test's question: the
group of 140 and the 223 plant have equal q_S and still get NO. The real UNVERIFIED part of the NO side is the
search-only row: floating-point bound and no independent certificate.

Corrections owed (chair; I edit none of these). The Nikulin misstatement appears in six places (referee's list, checked by grep):
1. `workshop/STATE.md:40` "weakest claims": "the Cartan-level NO (q_S, E-308/E-272 chain, Nikulin 1.13.3 UNVERIFIED)" -> "q_S/SNF
   NOs: elementary + sourced K_0 chain; search-only NOs (group of 140, r143 plant): exact enumeration on a 60-digit Gram, no
   interval bound, no independent truth".
2. `research/FINDINGS.md:54` (F-055 "What it does not say"): drop "the lattice step behind q_S (Nikulin Cor. 1.13.3) ...
   UNVERIFIED"; and "no in-domain planted pair exists" for |det S| in {3,4,5,6,11} means only "no q_S-different perturbation
   was found": a same-q_S search-NO plant exists (this round, |det S| 72, an integer form, not an algebra).
3. `workshop/cycles/002/retrospective.md:185-186` (PDFs): Nikulin "underwrites every Cartan-level NO (F-055, F-057)" is false (E-352).
4. `workshop/retrospectives/004-cycle-002.md:185-186`: the same sentence (copy of 3).
5. `workshop/cycles/002/backlog.md:21`: "Nikulin 1979 (1.13.3, underwrites every Cartan-level NO)" -> needed by no NO (E-352).
6. `workshop/DIGEST.md:44`: "the Cartan-level NO's necessity step (Nikulin 1.13.3 UNVERIFIED, q_S only)" -> as in 1.
Also owed (referee): E-352's "Nikulin 1.9.4 numbering unchecked" (E-314 docstring) is still open.

Plants (`skeptic_plant.out`; 16 runs = 8 bases x seeds 7, 8; in domain = det C 1, det S, signature (10,1), charpoly):

| outcome | count | search |
|---|---|---|
| in domain, q_S differs | 22 | 22 NO (vectors at slack 5: 2..316) |
| in domain, same q_S, a fine invariant differs | 0 | -- |
| in domain, same q_S, same fine | 438 | 96 searched: 95 YES, 1 NO (the 223 plant) |

Caps (`skeptic_zphi.plant`): q_S plants kept at most 6 per base and seed (`maxfine`; never binding, the largest count was 6 at
222230000 seed 7, so all 22 found were searched); same-fine plants searched at most 6 per base and seed (`maxsame`; binding:
96 of 438). Bases 306000030, 240040030, 330400230 produced no q_S plant in either seed.

Join inside (SNF, q_S) classes (`skeptic_join11.out`): 57 groups, 60 nontrivial classes plus the trivial g0, 12 642 members,
2 542 searches, 0 NO, 0 errors. (Submitted as 2 525: g33 has two q_S classes of 18 whose JOIN lines are textually identical,
and a `sort -u` while merging overlapping slices dropped one; 17 tests lost.) The file is now regenerated in the stated slices,
one `done` line per slice, plain concatenation, no dedup (header lines say so).
Census (`skeptic_census11.out`): 81 coarse classes; q_S splits 3 (g33, g61, g63; known, E-265); fine splits inside a q_S class 0.
Regenerated with stable quipu labels (first 8 hex of sha1(str(q)); `KEY` lines print the label -> quipu). The submitted labels
were `hash(str(q)) % 997`, randomized per process, so not comparable across runs.

Exact re-run (`skeptic_exact.out`): rational G' (denominator 10^40) from the 60-digit G_r on the same LLL basis, exact LDL^T,
Fincke-Pohst in Fractions to bound + 1e-20, then exact integer check of every vector.

| pair | rank | max G_r err | lambda_min | float Q err | slack 0.5 | slack 5 | slack 30 |
|---|---|---|---|---|---|---|---|
| 223 plant (n = 11) | 17 | 1.07e-14 | 0.973 | 2.3e-12 | 33 vec, NO | 89 vec, NO | 64 519 vec, NO (318 s) |
| 223 base vs itself (control) | 17 | 8.9e-15 | 0.386 | 4.8e-12 | 24 vec, 2 sol, YES | 83 vec, 6 sol, YES | -- |
| group-of-140 pair (n = 12) | 14 | 1.46e-13 | 2.029 | 1.3e-11 | 12 vec, NO | 21 vec, NO | -- |

Vector counts equal the float search's (33 / 89 / 64 519).

## Reproduction

```
timeout 10m .venv/bin/python -W ignore workshop/rounds/143/skeptic_zphi.py census 11 LO HI   # slices 0 41, 41 70, 70 76, 76 78, 78 79: 27 s..271 s each
timeout 10m .venv/bin/python -W ignore workshop/rounds/143/skeptic_zphi.py join 11 LO HI     # slices 0 42, 42 50, 50 62, 62 70, 70 79: <= 8 min each
timeout 10m .venv/bin/python -W ignore workshop/rounds/143/skeptic_zphi.py plant 223040030 3 150000 7   # about 30 s per base and seed
timeout 10m .venv/bin/python -W ignore workshop/rounds/143/skeptic_plant223.py find          # 18 s, writes skeptic_plant223.json
timeout 10m .venv/bin/python -W ignore workshop/rounds/143/skeptic_plant223.py slack 0.5 5 30  # 5 min
timeout 10m .venv/bin/python -W ignore workshop/rounds/143/skeptic_plant223.py module        # 5 s; also: consistency (10 s), local 2 1 (3 s)
timeout 10m .venv/bin/python -W ignore workshop/rounds/143/skeptic_exact.py plant223 0.5     # 3 s (also 5: 4 s; 30: 318 s)
timeout 10m .venv/bin/python -W ignore workshop/rounds/143/skeptic_exact.py g140 0.5         # 2 s (also 5)
```

## Prior record

E-352 (round 137) already retired Nikulin as load-bearing for every NO: part (4) is a rediscovery, useful only for
the exact corrections above. E-265/E-292 found the q_S splits at n = 11; E-314 the one earlier planted group; E-269 /
E-356 the search-only NO at n = 12 (group of 140). New: the fine-invariant census and in-class search at n = 11, four
more q_S-planted groups, and a same-q_S, module-isomorphic planted integer form with an exact-enumeration NO.

## Code changed

None in the library. New: `workshop/rounds/143/skeptic_zphi.py` (after review: stable quipu labels with a printed key), `skeptic_plant223.py`,
`skeptic_exact.py` (after review; imports `rounds/139/theorist_zcong.py` unchanged).

## Next

- theorist: an independent truth for the 223 plant: the unit or Hermitian-form obstruction on the degree-6 piece
  (the module part is an isomorphism, so it is there or in the glue) -- else it stays a search-only NO.
- toolsmith: interval (not 60-digit) Gram, e.g. G_r entries in Q(lam) with an isolated root, to make the exact NOs certified.
- skeptic: mod 4, 8 and 3^k equivariant congruences for the 223 plant (4^17, 3^17 brute force too big; needs lifting);
  the 18 sampled classes searched in full; n = 12 same census.
