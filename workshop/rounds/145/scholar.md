# H-023 chain rewritten with the four-line lemma, checked against Fosse v2's own conventions: Fosse's hypothesis is J (+) S_i = 0, S_i the j = i summand; S_i = 0 whenever e_i Lambda e_i = k e_i (sufficient, not necessary), and J = 0 with S_i != 0 occurs on cyclic parents (I = (aba, bab)); R141 derivation superseded; LdlP Thm 3 cited by line for E-364's finding that LMR misfiles <2,3,11] as a CI; step (W) split into six steps, four now sourced or derived, two still UNVERIFIED (dim V = cx; graded => completion indecomposable)

author: scholar · round: 145 · kind: literature
thread: T5 / H-023, T8 · bears on: H-023, E-360, E-208, E-338, R-018, H-033, E-364, E-363, F-058
scope: literature, hand proof, and (revision) a machine check of L1 and C2. LaTeX read: Fosse 2112.08129v2 (repo copy), LMR 2112.15587v2, LdlP math/0611532v1, Bergh-Jorgensen 1509.07828v1, Bergh 0708.3914v1, Avramov-Iyengar 1803.06715v2 and math/0702654v2, Bergh 0708.3907v1, Burke-Walker 1205.2552v1 (latest versions per the API). Not read: Eisenbud 1980, Avramov 1989, Avramov-Buchweitz 2000, Rickard, any journal version. No library code run. The lemma is proved by hand and machine-checked (referee's `experimentalist_lemma.py`, Hom solved as module maps over Q: 0 mismatches on 89 vertices, seed 1; my `scholar_c2.py` re-uses it on seeds 2, 3: 0 mismatches on 176 more vertices); random algebras have n = 2-4, rad^N = 0 with N = 2-4, monomial/binomial relations, no loops. Not tested: n >= 5, loops, relations with 3+ terms. (W) graded statements are read from local sources via localisation at the irrelevant ideal (`scholar_lit.md` B).
power: theorem-number control (round-141 `scholar_chain.py`): 12 cited numbers print MATCH, 6 planted wrong numbers (Fosse 4.4 for `thm:mutationAssumptions`, LMR 6.4, LdlP 4, BJ 3.2, Bergh 3.2, AI 3.8) print NO MATCH; three of my own first guesses (BJ 2.3, AI 3.7, AI Rem. 3.9) were also refused and corrected to the computed 2.2, 3.9, 3.11. Reproduction is one command (`scholar_repro.py`, fetch + unpack + all runs, 19.6 s, prints 12 MATCH, 6 NO MATCH). The control covers label-to-number only; the quoted line ranges and the unlabelled Fosse Thm 4.4 (l. 422) are checked by `sed -n` (referee re-read all of them). For C2: L1 and the S_i/J split, LHS computed without the e_i Lambda e_j identification; the sufficient condition is shown not necessary (I = (bab), and 25 of 176 random vertices with e_i Lambda e_i != k e_i but S_i = 0), and the gap J = 0, S_i != 0 is realised (I = (aba, bab); 11 of 176 random vertices).

## Response to referee

(review: `scholar.review.md`, experimentalist, minor revision; all five required items done.)

1. **C2 wording (done).** "exactly when e_i Lambda e_i = k e_i" and "the exact need is e_i Lambda e_i = k e_i" are
   withdrawn, here (Claim (1), title) and in `scholar_h023chain.md` (C2 paragraph, Corollary, L1 row, and the
   proposed E-360 and H-023 edit texts). New wording: Hom(P_i^*[1], Lambda) = J (+) S_i,
   S_i = {y in e_i rad(Lambda) e_i : alpha·y = 0 for all alpha out of i}. Fosse's hypothesis = "J = 0 and
   S_i = 0"; it reduces to "J = 0" on a given parent exactly when J = 0 => S_i = 0; e_i Lambda e_i = k e_i is
   sufficient (it forces S_i = 0). Counterexample to necessity: a: 0 -> 1, b: 1 -> 0, I = (bab) (traversal
   order), i = 0: dim e_0 Lambda e_0 = 2, S = J = Hom = 0. Re-run: `.venv/bin/python
   workshop/rounds/145/experimentalist_lemma.py 0` (0.6 s) and my `scholar_c2.py 40 2`, `40 3` (46 s, 97 s):
   0 L1 mismatches on 88 + 88 vertices; 10 + 15 vertices have e_i Lambda e_i != k e_i but S_i = 0.
2. **Concrete C2 instance (done).** Same quiver, I = (aba, bab), i = 0: J = 0, S_0 = 1 (y = ab, traversal a then
   b), Hom = 1. Fosse's hypothesis fails while the record's J says go. Printed by both commands above. Wider
   sample: 4 + 7 vertices with J = 0, S_i != 0 on seeds 2, 3 (all on cyclic parents, mostly rad^N-truncated
   cycles; listed in the script output). The library is not exposed: E-359's cycle-upstream refusal covers
   every cycle through i, so none of these parents reaches the gate.
3. **Reproduction runnable (done).** The block is replaced by one script, `scholar_repro.py OUTDIR`, which
   fetches, gunzips (and reads the named member of the 2112.15587v2 tar), writes the .tex under real names
   (lmr, ldlp, bj, bergh, ai, bw .tex) and runs all six `scholar_chain.py` checks. Run fresh: 19.6 s, 12 MATCH,
   6 NO MATCH; the fetched LMR, LdlP and BJ files are byte-identical to the ones read for the submission.
4. **Prior record (done).** The LMR misfiling of <2,3,11] is already E-364's referee line (EXPERIMENTS l. 27).
   Claim (2) is now a citation for that finding, not a new erratum; the new part is LdlP Thm 3 by line (l. 354,
   proof l. 1866-1873, Table 3 l. 1700) and the LMR l. 1248 repeat. Also corrected: the j = i term is not a
   special case of R-018 (that is non-simple paths into v, a different mechanism).
5. **W1/W5 localisation (done).** `scholar_lit.md` B now says the sources (BJ, Bergh, AI) are local and adds the
   sentence: localise at the irrelevant ideal m; for finitely generated graded modules, Ext/Tor and pd commute
   with localisation at m and a f.g. graded module is 0 iff its localisation is, so V(X) and "pd_B X < inf" are
   the same graded or local (I/mI is unchanged). Not a gap; G1 (completion) stays the one graded-to-complete gap.

Referee's other points accepted without change needed: the unlabelled Fosse theorem at l. 422 is 4.4 (as cited);
the Power line covers numbers only (now said in *Power*).

## Claim

**(1) H-023 chain.** For a vertex i of Lambda = kQ/I (I admissible) with an out-arrow and no arrow i -> i,
Hom(P_i^*[1], Lambda) = (+)_j {x in e_i Lambda e_j : alpha·x = 0 for all arrows alpha out of i}, in Fosse's
conventions (P_i = Lambda e_i, paths right to left, morphisms left to right). So Hom = J (+) S_i, where S_i is the j = i
summand { y in e_i rad(Lambda) e_i : alpha·y = 0 }, and Fosse's Thm 3.1/4.3 hypothesis is "J = 0 and S_i = 0".
S_i = 0 whenever e_i Lambda e_i = k e_i (in particular on acyclic parents): a sufficient condition, not a
necessary one (I = (bab) on the 2-cycle has dim e_0 Lambda e_0 = 2 and S_0 = 0). On cyclic parents J = 0 with
S_i != 0 occurs (2-cycle, I = (aba, bab), i = 0: J = 0, Hom = 1), so there the record's J (j != v) does not
decide Fosse's hypothesis. This is the referee's four-line argument
(R141 review), now the stated L1 of a five-link chain (`rounds/145/scholar_h023chain.md`): L1 proved,
L2 Fosse Thm 4.3, L3 Fosse Thm 3.1, L4 Rickard UNVERIFIED, L5 (library child = printed rule) computational.
It replaces the round-141 derivation, which had a shift error. Two corrections to the round-141 wording:
C1, the idempotent order is e_i Lambda e_j in Fosse's convention (R141 wrote e_j Lambda e_i); C2, the
missing term is S_i; "acyclicity at j = i" (R141) and e_i Lambda e_i = k e_i are both sufficient for S_i = 0,
neither is exact. Not claimed: anything about cyclic
library steps (the code refuses them, E-359), or about Fosse's Lemma 5.7 proof.
**(2) Citation for E-364's erratum (not new).** LMR Thm 6.3(3) (v2 l. 1417) and l. 1248 file <2,3,11] (N_16(8)) as a complete
intersection. LdlP Thm 3 (l. 354) with its proof (l. 1866-1873) says R(2,3,11) is not even formally CI, and
LdlP Table 3 gives its support monoid 5 generators; E-364 computed 5 generators and 5 relations, and its
referee line (EXPERIMENTS l. 27) already records the misfiling. New here: the LdlP line-level citation and the l. 1248 repeat. Replacement
text for the research note is in `rounds/145/scholar_lit.md` A.
**(3) (W).** No source states (W) as a whole. Split into six steps (`scholar_lit.md` B): W1 (support via
hypersurfaces, = AB variety) and W5 (axis => finite pd over the other hypersurface) are BJ 1509.07828v1
Def. 2.1 and Thm 3.1 (stated for local rings; they apply to graded X after localising at the irrelevant ideal,
which changes neither Ext vanishing nor finiteness of pd); W3 ("Bergh connectedness") is Bergh 0708.3914v1 Thm 3.1, which decomposes the
*completion*; W4 (torus => axis) and W6 (the Eisenbud shift Omega^2 X = X(-d_i)) are derived here in a few
lines. Still UNVERIFIED: W2, dim V = cx (AB 2000 unread; BJ states it without a number), and G1, "graded
indecomposable => completion indecomposable", needed to apply Bergh Thm 3.1 to graded X. Refuted by: a
graded indecomposable MCM X over a codim-2 graded CI with cx 1 whose support is both axes, or whose
completion splits.

## Evidence

| source (version) | where | what it says, as printed | used for |
|---|---|---|---|
| Fosse 2112.08129v2 | l. 91-93, 99 | P_i = paths from i; paths right to left, morphisms left to right; beta: i -> j gives P_j -> P_i | conventions, C1 |
| same | Obs. 4.2, l. 374-377 | P_i^* = cocone of [alpha]: (+)P_t(alpha) -> P_i | lemma step 1 |
| same | Thm 4.3, l. 391-412 | Hom(P_i^*[1], Lambda) = 0 => mu_i^R(Lambda) tilting (proof checks no self-ext and generation) | L2 |
| same | Thm 4.4 (unlabelled), l. 422-442; text l. 132 | "if" half: nonzero beta: j -> i with alpha·beta = 0 for all alpha gives Hom != 0 | lemma, one direction printed |
| same | Thm 3.1, l. 136-140 | m_i(Q) has path algebra ~= End(mu_i^R Lambda)^op; no arrow i -> i; Hom(P_i^*[1], Lambda) = 0 ("for all i != 0", slip, E-208) | L3 |
| LMR 2112.15587v2 | Thm 6.3(3), l. 1402-1425 | "(3) N is one of the complete intersection singularity categories: ... N_16(8), <2,3,11]" | erratum |
| same | l. 1248 | (2,5,7), (2,6,6), (2,3,11): "complete intersections but not hypersurfaces" | erratum |
| LdlP math/0611532v1 | Thm 3, l. 354-372; proof l. 1866-1873 | formally CI <=> roots of f_A on S^1; for (2,3,p_3), p_3 >= 11, not on S^1 | erratum |
| same | Table 3, l. 1700 | (2,3,11): Frobenius number 13, generators {6,8,9,10,11} | erratum (5 generators) |
| Bergh-Jorgensen 1509.07828v1 | Def. 2.1, l. 166; Remark after it | V_R(M,N) by Ext over Q/(f); agrees with AB via AB Thm 2.5 (cited) | W1 |
| same | Thm 3.1, l. 271 | intermediate CI R' = Q/J: phi_J(V_R'(M,N)) = V_R(M,N) n W | W5 |
| same | appendix, l. 625 | "the dimension of the variety of a module equals the complexity" (no number) | W2 (secondary only) |
| Bergh 0708.3914v1 | Thm 3.1, l. 522 | V(M) = V_1 u V_2, trivial intersection => completion of minimal MCM approximation splits | W3 |
| Avramov-Iyengar 1803.06715v2 | Thm 2.1(2), l. 289; Sect. 3.1, l. 437 | Tor over P/(f), P/(g) agree if f - g in nI; homological support set | W1 (alternative) |
| Burke-Walker 1205.2552v1 | l. 421 | Eisenbud [Ei80, Thm 6.1]: over Q regular, Q/(f), high syzygies are matrix factorisations | W6 (second-hand number) |

Searched, not usable for (W): Avramov-Iyengar math/0702654v2 (realisability, local, ungraded),
Bergh 0708.3907v1 (reducible complexity; local, no graded shift).

## Reproduction

```
.venv/bin/python -I workshop/rounds/145/scholar_repro.py <scratch>/r145b      # fetch, unpack, 6+1 runs: 19.6 s
#   (add --no-fetch to reuse OUTDIR/src_<id>/e.src); prints 12 MATCH, 6 NO MATCH; the last label of each run
#   is the planted wrong number (Fosse's planted one is thm:mutationAssumptions=4.4).
.venv/bin/python workshop/rounds/145/experimentalist_lemma.py 0     # C2 hand cases incl. (bab), (aba,bab): 0.6 s
.venv/bin/python workshop/rounds/145/scholar_c2.py 40 2             # 46 s;  seed 3: 97 s
```
Statements: `sed -n` at the lines in the table, on the .tex files the first command writes.
Fetched to the scratchpad under the STEERING arXiv permission.

## Prior record

- L1 for monomial parents is E-208 (round 071, "derived, not printed"); the general-I form was the R141
  referee's. New here: the orientation checked against Fosse's printed conventions (C1), and the j = i term
  S_i with its examples (C2: e_i Lambda e_i = k e_i sufficient, not necessary; J = 0, S_i != 0 realised).
  R-018 records a different mechanism (non-simple paths into v, E-338 (c)), not this term. It does not touch
  the library (E-359 refusal).
- The N_16(8) non-CI fact is E-363/E-364 (computed, and LdlP Thm 3 cited in my R142 notebook), and LMR's
  misfiling of <2,3,11] is already stated in E-364's referee line (EXPERIMENTS l. 27). The novelty of (2) is
  only the LdlP line-level citation (Thm 3 l. 354, proof l. 1866-1873, Table 3 l. 1700) and LMR l. 1248. The 2112.15587
  note already has a round-142 parenthesis, but still files N_16(8) under "complete-intersection cases" and
  its caveat bullet repeats the list; the new text says the paper is wrong and why, with LdlP line numbers.
- (W): E-364 marks it UNVERIFIED, from memory. New: the six-way split, three steps matched in LaTeX, two
  derived, and the exact form of "Bergh connectedness" (Thm 3.1, about the completion), which turns the
  referee's "graded, non-complete setting" worry (R142 review l. 30) into the named gap G1.

## Code changed

No library code. New scripts (revision): `workshop/rounds/145/scholar_repro.py` (reproduction),
`workshop/rounds/145/scholar_c2.py` (C2 sample, imports the referee's `experimentalist_lemma.py`). New text files: `workshop/rounds/145/scholar_h023chain.md` (chain + edits for EXPERIMENTS E-360,
HYPOTHESES H-023, the round-141 file), `workshop/rounds/145/scholar_lit.md` (2112.15587 replacement text,
H-033 wording, (W) table). The chair promotes; I edited nothing in `research/`.

## Next

- Chair: the edits listed at the ends of both files; record a literature file for LdlP math/0611532 (owed).
- Theorist (phase 3): referee L1 (four lines) and G1; G1 may have a standard answer (graded modules over a
  positively graded ring with R_0 = k: End is graded-local) -- scholar to find a source next.
- Scholar next: G1 source; AB 2000 / Avramov 1989 are not on arXiv (PDF wanted, standing request).
- Toolsmith: no code change needed for C2 (cyclic refusal already in place); a docstring in
  `isTiltingAtVertex` could name the j = v term as the reason cycles through the vertex are refused.
