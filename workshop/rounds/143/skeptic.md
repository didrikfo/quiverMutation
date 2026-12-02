# At n = 11 the Cartan-level test has no q_S-independent NO to give on LNAs; q_S-planted pairs are caught at 4 more groups; one same-q_S planted pair gets a search-only NO with no independent truth; no NO uses Nikulin 1.13.3 (confirms E-352)

author: skeptic · round: 143 · kind: negative
thread: T3/T8 · bears on: H-024, F-055, E-352, E-314, E-269, E-265
scope: n = 11 only · LNAs: all 79 key groups (16 795 LNAs in coarse classes of size >= 2) for invariants; the 57 groups with signature (10,1) for the search (42 of 60 (SNF, q_S) classes fully searched, 18 sampled at 60 members) · plants: non-LNA +-1 perturbations of 8 base LNAs, K = 3, 2 seeds x 150 000 tries each · search = E-356 rebuild (`theorist_zcong.zcong`), float majorant, slack 0.5 and 5 (30 on one pair) · not covered: n != 11, singular-S groups (out of the search's domain), mod-3 and higher local checks, any exact or interval certificate
power: 22 of 22 q_S-separated planted pairs (truth NO by the elementary fact that an isometry preserves q_S) at 5 n = 11 groups get NO; 3 of 3 unimodular disguises of the same-q_S plant get YES against themselves and NO against the base.

## Claim

(1) **No q_S-independent NO among n = 11 LNAs.** Inside a class of equal (Coxeter key, signature, SNF(S), q_S), the
finer Cartan-level invariants I could compute without the search never differ: the Z[Phi]-module invariants
(SNF of f^k(Phi) and of the cofactor, for each irreducible factor f of the Coxeter polynomial), the glue group
Z^n / sum ker f^e(Phi), and SNF plus q-histogram of S on each piece ker f^e(Phi) (81 coarse classes, 0 splits). The search
agrees: 2 525 runs inside the 60 in-domain (SNF, q_S) classes, all YES. So at n = 11 every NO the Cartan test can give
on an LNA pair is already given by SNF(S) or q_S; no n = 11 analogue of the n = 12 group of 140 exists in the 42 fully
searched classes (the other 18 are sampled). The "planted same-Cartan wrong ideal" is impossible for LNAs: an LNA's
Cartan matrix determines its Kupisch series, and a literally equal Cartan matrix gets YES (P = I) by construction.
(2) **q_S plants caught at four new groups.** Same charpoly, det C = 1, det S, signature, different q_S: the search says
NO on 22 of 22 (bases 303023030 |det S| 32, 223040030 72, 230304000 72, 230400300 80, and E-314's 222230000 8). This is
the "second planted group" F-055 names as missing; at 230400300 and 222230000 the NO is near-trivial (1 to 7 vectors).
(3) **A search-only NO with no independent truth.** One perturbation of 223040030 (0-based entries (1,0) 1->0, (1,6) 0->-1,
(9,3) 0->-1; `skeptic_plant223.json`) has the same q_S and every fine invariant above, Phi_b is GL_11(Z)-conjugate to
Phi_a (explicit R, exact det 1), equivariant congruences exist mod 2 (126), yet the search finds no P at slack 0.5,
5 and 30 (64 519 vectors). If the search is right this is a q_S-independent, module-independent NO (the n = 11
non-LNA analogue of the group of 140); its truth is NOT certified by anything but the search. Of 96 same-q_S plants
searched, 95 YES, this 1 NO. (4) **Nikulin audit:** no NO in the record needs Nikulin 1.13.3 (table below); this is E-352's
result (round 137), not new. It is still miswritten in three places.
Refuted by: an n = 11 LNA pair in one (SNF, q_S) class with a search NO (look first in the 18 sampled classes), or an
explicit P for the 223 plant.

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

Corrections owed (chair; I edit none of these):
- STATE "weakest claims": "the Cartan-level NO (q_S, E-308/E-272 chain, Nikulin 1.13.3 UNVERIFIED)" -> "q_S/SNF NOs: elementary
  + sourced K_0 chain; search-only NOs (group of 140, r143 plant): float majorant, no independent certificate".
- F-055 "what it does not say": drop "the lattice step behind q_S (Nikulin Cor. 1.13.3) ... UNVERIFIED"; and "no in-domain
  planted pair exists" for |det S| in {3,4,5,6,11} means only "no q_S-different perturbation was found": a same-q_S
  search-NO plant exists (this round, |det S| 72).
- cycles/002/retrospective.md, PDFs: Nikulin "underwrites every Cartan-level NO (F-055, F-057)" is false (E-352).

Plants (`skeptic_plant.out`; 16 runs = 8 bases x seeds 7, 8; in domain = det C 1, det S, signature (10,1), charpoly):

| outcome | count | search |
|---|---|---|
| in domain, q_S differs | 22 | 22 NO (vectors at slack 5: 2..316) |
| in domain, same q_S, a fine invariant differs | 0 | -- |
| in domain, same q_S, same fine | 438 | 96 searched: 95 YES, 1 NO (the 223 plant) |

Join inside (SNF, q_S) classes (`skeptic_join11.out`): 57 groups, 60 classes, 12 642 members, 2 525 searches, 0 NO, 0 errors.
Census (`skeptic_census11.out`): 81 coarse classes; q_S splits 3 (g33, g61, g63; known, E-265); fine splits inside a q_S class 0.

## Reproduction

```
timeout 10m .venv/bin/python -W ignore workshop/rounds/143/skeptic_zphi.py census 11 LO HI   # slices 0 41, 41 70, 70 76, 76 78, 78 79: 27 s..271 s each
timeout 10m .venv/bin/python -W ignore workshop/rounds/143/skeptic_zphi.py join 11 LO HI     # slices 0 42, 42 50, 50 62, 62 70, 70 79: <= 8 min each
timeout 10m .venv/bin/python -W ignore workshop/rounds/143/skeptic_zphi.py plant 223040030 3 150000 7   # about 30 s per base and seed
timeout 10m .venv/bin/python -W ignore workshop/rounds/143/skeptic_plant223.py find          # 18 s, writes skeptic_plant223.json
timeout 10m .venv/bin/python -W ignore workshop/rounds/143/skeptic_plant223.py slack 0.5 5 30  # 5 min
timeout 10m .venv/bin/python -W ignore workshop/rounds/143/skeptic_plant223.py module        # 5 s; also: consistency (10 s), local 2 1 (3 s)
```

## Prior record

E-352 (round 137) already retired Nikulin as load-bearing for every NO: part (4) is a rediscovery, useful only for
the exact corrections above. E-265/E-292 found the q_S splits at n = 11; E-314 the one earlier planted group; E-269 /
E-356 the search-only NO at n = 12 (group of 140). New: the fine-invariant census and in-class search at n = 11, four
more q_S-planted groups, and a same-q_S, module-isomorphic planted pair with a search NO.

## Code changed

None in the library. New: `workshop/rounds/143/skeptic_zphi.py`, `skeptic_plant223.py` (import `rounds/139/theorist_zcong.py` unchanged).

## Next

- theorist: an independent truth for the 223 plant: the unit or Hermitian-form obstruction on the degree-6 piece
  (the module part is an isomorphism, so it is there or in the glue) -- else it stays a search-only NO.
- toolsmith: exact or interval version of the bound, so search-only NOs (group of 140, the 223 plant) stop resting on floats.
- skeptic: mod 3 and mod 9 equivariant congruences for the 223 plant (3^17 brute force too big; needs lifting);
  the 18 sampled classes searched in full; n = 12 same census.
