# A module-theoretic, non-author End(T) certificate says YES at 2 000 randomly drawn gate-admitted F steps (n = 10, 11, depth <= 4, seed `skeptic161`), none of whose children has an arrow parallel to another path, and at the 129 depth-4 steps of that missing class which E-392's outputs list; NO on all 9 297 planted wrong children with known truth

author: skeptic · round: 161 · kind: result
thread: T5 · bears on: F-060, H-023, H-034, E-381, E-389, E-392, E-395, E-396
scope: n = 10, 11 only; F side; default gate; acyclic parents and children; depth <= 4 (212 / 369 / 625 / 794 steps at depth 1 / 2 / 3 / 4); a sample uniform on random walks, not on steps. **The random sample has no ambiguous child** (ambiguous: some arrow is parallel to another path; 0 of 2 000); that class is covered by recorded steps only: E-392's 129 listed ones and E-390's 22 hits, all at depth 4 and all selected, not random. Not covered: ambiguous children outside those 151 (their number in E-392 is not known), R steps, cyclic parents or children, depth >= 5, n >= 12, the rest of E-392's 236 292 steps.
power: NO on 7/7 known J = 1 steps (E-080 @4, E-357 b6 and a6, the 4 exit steps of E-379), where the truth was recorded by others; NO on 9 297/9 297 truth-NO planted children in the sample, and on 40/40 same-Cartan same-profile non-isomorphic ones at E-390's hit steps, and on 97/97 such ones at the 129 listed steps. Legs shown live: J, MOR, REL, SURJ, DIM. The EXT leg never fired (it cannot, see By-product).

## Response to referee

1. *No ambiguous child in the sample.* Done. I finished the classification: **0 of 2 000** (n = 10: 0 of 1 000; n = 11: 0 of 1 000, no index left out). It is now in the title, the scope line and the claim. The predicate is live: it says "ambiguous" at 22/22 hit children and 129/129 listed ones.
2. *E-392's 129 listed steps.* Done, new mode `listed`: **129/129 YES** (71 at n = 10, 58 at n = 11), all J = 0, all ambiguous. Of 1 034 degenerations (12 tries; my own seeds, so the counts differ from yours), 879/879 with truth NO by dim Der_E are refused, 97 of them same-profile. The 155 truth-open ones are refused too and not counted. The output prints one line and one step key per step.
3. *Chair line.* Done. No overlap between the 129 and E-395's 37 (literal parent presentation and vertex), nor between the 129 and the 2 000 (crc32 key). That the 2 000 and the 37 are disjoint is your comparison; I did not repeat it.
4. *Scope wording.* Adopted: "2 000 further steps". The 0.15 % bound now says that it carries no information on ambiguous children.
5. *Degeneration type.* Adopted, on your count: the 566 you looked at in the random sample are all pure weight limits, so that plant row does not test the unipotent type.
6. *Gate-refused vertices.* Cited as your result, not re-run: NO by J at 1 745/1 745. It is a better NO control than my 7.
7. *By-product.* Your check is added there, with its limit: outside acyclic parents J = 0 is sufficient, not necessary.

Not done: a random sample of ambiguous children. The walk does not reach them (0 in 2 000), so it needs a differently aimed draw.

## Claim

At each of 2 000 distinct (parent, vertex) steps, drawn by a fixed rule, J = 0 and the library child is isomorphic to End(T), vertex-preserving, over Q. The certificate is new code by a different method: honest module homomorphisms, with no complexes, homotopies, Lemma H formula or Groebner step. It adds a non-author certificate at 2 000 further steps to F-060's 37; 1 895 of them start at LNAs that are not roots of E-392.

**What the random sample lacks.** Call a child *ambiguous* if some arrow is parallel to another path (an arrow or longer). Only there is a vertex-fixing change of arrows a -> a + lam q possible, so only there can a guessed arrow image be wrong by more than a scalar; E-390's hits and B' live there. None of the 2 000 children is ambiguous. For this class the evidence is recorded steps only: YES at the 129 that E-392's seeded outputs list (a depth-4 child with a certified same-profile non-isomorphic degeneration), and at E-390's 22 hits.

It does **not** say every E-392 step has a non-author certificate, and it is not a proof of Step 4. With 0 failures in 2 000, the 95 % upper bound on the failure rate is about 0.15 % for this walk distribution (about 0.4 % on the 794 depth-4 steps). The bound says nothing about ambiguous children, and the 151 recorded ones are selected, so they give no rate. One NO on a gate-admitted J = 0 step that is a real non-isomorphism would refute H-023's Step 4.

## Evidence

**Method** (`skeptic_endmod.py`). Hom_A(-, A) turns the k-summand of T into delta: A e_k -> (+)_j A e_{t(a_j)}, s |-> (s a_j)_j, over the arrows a_j out of k, and J = ker delta. If J = 0 the k-summand is the left module M = coker delta. With N_x = A e_x (x != k) and N_k = M, e_x End(T) e_y = Hom_A(N_x, N_y). Every N_x is an explicit quiver representation over Q, and dim Hom is the solution space of the intertwiner equations.

| leg | checks | gives |
|---|---|---|
| J, EXT | delta injective; Ext^1(M, N) = 0 | N is a tilting module |
| MOR, REL | arrow images are homomorphisms; child relations act as 0 | algebra map child -> End(N) |
| SURJ | path images span every Hom(N_x, N_y) | onto |
| DIM | dim e_x B e_y = dim Hom(N_x, N_y), by my own ideal recursion | bijective |

Shared inputs: the parent and child as the library presents them, and the key order of `procedure._Arrows`, used to guess the arrow images. A wrong guess can only produce a NO.

**Sampling rule.** `Random('skeptic161:<n>:<i>')`, i = 0..999 for each n: uniform LNA, depth 1..4 with weights 1:2:3:4, each move uniform among gate-admitted vertices, last move certified. No walk had to be redrawn. All 1 000 steps are distinct at each n. 95 (n = 10) and 10 (n = 11) of them start at a root of E-392. Indices n = 11, 0..19 and a few with i >= 5000 were also used while writing the plants; the rule and the certificate legs did not change afterwards.

**Library children: YES 2 000, NO 0.** "Slot" is the largest number of parallel paths in the child; 1 029 children have a relation with at least 2 terms.

| depth | slot 1 | slot 2 | slot 3+ |
|---|---|---|---|
| 1 | 152 | 60 | 0 |
| 2 | 197 | 146 | 26 |
| 3 | 290 | 265 | 70 |
| 4 | 332 | 340 | 122 |

**Planted wrong children.** Truth comes from outside the certificate: the library's Cartan matrix, or dim Der_E (`experimentalist_bprime.derE`) when the Cartan matrices agree.

| plant | truth NO | caught | failing legs |
|---|---|---|---|
| a relation dropped | 2 000 | 2 000 | DIM |
| a relation loses one term | 1 029 | 1 029 | REL 644, DIM+REL 385 |
| wrong substitution: Note relation loses a term, then the library's `reduce` | 367 | 367 | DIM 257, DIM+REL 58, REL 52 |
| wrong substitution: Note relation, sign flipped, then `reduce` | 44 | 44 | DIM+REL |
| two arrow heads swapped | 1 597 | 1 597 | DIM+SURJ |
| one arrow reversed | 2 000 | 2 000 | DIM+SURJ |
| flat degeneration, same Cartan matrix (up to 3 per child) | 2 260 | 2 260 | REL |
| **total** | **9 297** | **9 297** | |

- 394 of the 9 297 (348 reversed, 45 swapped, 1 Note) are certified wrong for vertex-preserving isomorphisms only, because the labelled Cartan matrix differs but the dimension does not.
- **Not counted as caught:** 1 091 sign flips (1 029 in a child relation, 62 in a Note) were refused by REL, but Cartan matrix and dim Der_E do not separate them from the child. Many may be isomorphic by rescaling arrows. A fixed-map certificate refuses those too.
- **Inert:** 1 307 Note corruptions gave back the child's own presentation, because the substituted arrow occurs nowhere else.
- **Never occurred:** "Note substitutes a wrong parallel path" and "parallel arrows swapped in one relation" had no instance in the sample. For the second this follows from the sample having no ambiguous child: two parallel arrows would make one.
- Planted wrong maps: a free arrow sent to 0 was refused 1 228/1 228 by SURJ alone; one vertex component negated, 1 989/1 989 with MOR among the failing legs.

**Recorded steps.** All 39 J = 0 controls are YES (Fosse Ex. 3.1, whose Hom table equals the hand table of round 150 in every slot; 14 E-357 rows; 24 E-379 steps). The 22 depth-4 hit children of E-390 are YES. Their 340 degenerations are all NO, including the 40 same-profile ones with truth NO.

**E-392's listed steps** (added in revision). E-392's seeded outputs print a "held-out plant(s)" line for each depth-4 'other' child with a certified same-profile degeneration.

| n | listed | J = 0 | ambiguous | child YES |
|---|---|---|---|---|
| 10 | 71 | 71 | 71 | 71 |
| 11 | 58 | 58 | 58 | 58 |

Their degenerations: 782 other-profile and 97 same-profile with truth NO (dim Der_E), all refused by REL; 155 same-profile truth-open, also refused.

**What the plant count is worth.** Where the child is a YES, any other ideal of the same dimension must fail REL, and any smaller ideal must fail DIM. So the plants test that the code computes what it says; they are not 9 297 independent facts. This holds for the 879 at the listed steps too. The NO controls that do not have this form are the 7 J = 1 steps and the referee's: at 1 745/1 745 gate-refused vertices of 480 sampled parents the certificate says NO by J alone, with J = 0 at all 2 297 gate-admitted ones.

**By-product (hand proof, no new data): in F-060's scope, J = 0 makes this a classical tilting module over A^op.** If J = 0 and k has no loop:
1. 0 -> A e_k -> (+)_j A e_{t(a_j)} -> M -> 0 is exact, so pd M <= 1, and it is also the coresolution of A by add N.
2. Ext^1(M, N_x) = coker((+)_j e_{t(a_j)} N_x -> e_k N_x). Every element of e_k A e_y with y != k is a sum of a_j p_j, so the map is onto for N_x = A e_x and for the quotient M.

Hence D^b(mod) equivalence is the classical tilting theorem (Happel; Cline-Parshall-Scott; cited from memory, statement numbers **UNVERIFIED**) followed by k-duality. It does not need Keller 3.12, F1 or F2 (E-381). In Ladkani's terms this is Cor. 2.5 with Cor. 2.2 / Lemma 2.9, both in our summary of 1001.4765; that summary's remark that the positive side has "no module-level shortcut" holds over A but not over A^op. The step I am least sure of is the citation, not the two lines above.

The referee checked the argument: "no loop at k" is the only hypothesis used, and acyclicity is not needed (example: a: 1 -> 2, b: 2 -> 1, bab = 0, k = 1). Outside acyclic parents J = 0 is sufficient, not necessary, for T to be tilting, so there the statement is one-directional.

## Reproduction

```
timeout 10m .venv/bin/python -W ignore workshop/rounds/161/skeptic_endmod.py controls    # 2 s
timeout 10m .venv/bin/python -W ignore workshop/rounds/161/skeptic_endmod.py hits        # 20 s
# shards LO = 0, 125, ..., 875 for N = 10 (about 70 s each) and N = 11 (260-525 s each, 4 in parallel)
timeout 10m .venv/bin/python -W ignore workshop/rounds/161/skeptic_endmod.py sample N LO LO+125 --plants --degen 12 > shard.out
.venv/bin/python -W ignore workshop/rounds/161/skeptic_endmod.py tally shard*.out        # = skeptic_endmod_tally.out
# revision: classify in shards of 250 (n = 10, about 400 s each) and 50 (n = 11, 120-195 s each), 4 in parallel
timeout 10m .venv/bin/python -W ignore workshop/rounds/161/skeptic_endmod.py classify N LO HI   # = skeptic_endmod_classify.out
timeout 10m .venv/bin/python -W ignore workshop/rounds/161/skeptic_endmod.py listed             # 222 s, = skeptic_endmod_listed.out
```

The 16 shards took 15.5 min wall. The certificate itself is 7 s of the 3 683 s total; the rest is drawing steps with the library and the truth oracles. `hits` was added after the shards ran, and `classify` and `listed` in revision; the sampling and certificate code was not touched.

## Prior record

F-060 / E-392 / E-396: the same statement at 236 304 steps with author code. E-395: my earlier non-author isomorphism, 37 steps, on K^b tables with a solver. E-389: the author's Lemma-H certificate, which I read (docstring, `certify`, `tags`, `image` and the start of `EndT`) before writing mine, but did not import. My legs REL / SURJ / DIM have the same logical shape as his; the construction of End(T), the Hom computation and the ideal engine are different. I found no entry in `research/` that states the A^op tilting-module form.

## Code changed

None in `quivermutation/`, so no tests were run. New: `workshop/rounds/161/skeptic_endmod.py`, `skeptic_endmod_tally.out`, `skeptic_endmod_classify.out`, `skeptic_endmod_listed.out`.

## Next

- **Chair:** F-060's thin leg can read "non-author End(T) certificate at 2 000 random depth-<=4 steps (n = 10, 11; no child with an arrow parallel to another path), at the 129 depth-4 steps of that class listed by E-392, and at the 37 recorded ones of E-395 (no overlaps)". No status change.
- **Scholar:** match one numbered statement of the classical tilting theorem for D^b(mod). If it matches, H-023's condition "F1, F2 UNVERIFIED" can be replaced by it. Correct the "no module-level shortcut" line in the 1001.4765 summary.
- **Skeptic or toolsmith:** draw ambiguous children at random (for example, walks of E-392's pattern F_a F_a F_b F_c up to order) and count how many E-392's balls contain.
- **Optional, not proposed as sampling:** at 3.5 ms per step the certificate would add about 15 CPU-minutes to a rerun of E-392's whole ball; the cost of the walk itself is not measured here.
