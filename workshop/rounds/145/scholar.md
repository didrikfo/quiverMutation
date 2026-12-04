# H-023 chain rewritten with the four-line lemma, checked against Fosse v2's own conventions (it needs e_i Lambda e_i = k e_i, not acyclicity; R141 derivation superseded); LMR's "<2,3,11] is a CI" corrected from LdlP Thm 3; step (W) split into six steps, four now sourced or derived, two still UNVERIFIED (dim V = cx; graded => completion indecomposable)

author: scholar · round: 145 · kind: literature
thread: T5 / H-023, T8 · bears on: H-023, E-360, E-208, E-338, R-018, H-033, E-364, E-363, F-058
scope: literature and hand proof only. LaTeX read: Fosse 2112.08129v2 (repo copy), LMR 2112.15587v2, LdlP math/0611532v1, Bergh-Jorgensen 1509.07828v1, Bergh 0708.3914v1, Avramov-Iyengar 1803.06715v2 and math/0702654v2, Bergh 0708.3907v1, Burke-Walker 1205.2552v1 (latest versions per the API). Not read: Eisenbud 1980, Avramov 1989, Avramov-Buchweitz 2000, Rickard, any journal version. No algebra computed; no library code run. The lemma is proved by hand, not machine-checked.
power: theorem-number control (round-141 `scholar_chain.py`): 12 cited numbers print MATCH, 6 planted wrong numbers (Fosse 4.4 for `thm:mutationAssumptions`, LMR 6.4, LdlP 4, BJ 3.2, Bergh 3.2, AI 3.8) print NO MATCH; three of my own first guesses (BJ 2.3, AI 3.7, AI Rem. 3.9) were also refused and corrected to the computed 2.2, 3.9, 3.11. For the proof parts: n/a.

## Claim

**(1) H-023 chain.** For a vertex i of Lambda = kQ/I (I admissible) with an out-arrow and no arrow i -> i,
Hom(P_i^*[1], Lambda) = (+)_j {x in e_i Lambda e_j : alpha·x = 0 for all arrows alpha out of i}, in Fosse's
conventions (P_i = Lambda e_i, paths right to left, morphisms left to right). So Fosse's Thm 3.1/4.3
hypothesis equals "J = 0" exactly when e_i Lambda e_i = k e_i; on a parent with a nonzero cycle through i
there is an extra j = i term that the record's J (j != v) omits. This is the referee's four-line argument
(R141 review), now the stated L1 of a five-link chain (`rounds/145/scholar_h023chain.md`): L1 proved,
L2 Fosse Thm 4.3, L3 Fosse Thm 3.1, L4 Rickard UNVERIFIED, L5 (library child = printed rule) computational.
It replaces the round-141 derivation, which had a shift error. Two corrections to the round-141 wording:
C1, the idempotent order is e_i Lambda e_j in Fosse's convention (R141 wrote e_j Lambda e_i); C2, the
hypothesis needed is e_i Lambda e_i = k e_i, not "acyclicity at j = i". Not claimed: anything about cyclic
library steps (the code refuses them, E-359), or about Fosse's Lemma 5.7 proof.
**(2) Literature erratum.** LMR Thm 6.3(3) (v2 l. 1417) and l. 1248 file <2,3,11] (N_16(8)) as a complete
intersection. LdlP Thm 3 (l. 354) with its proof (l. 1866-1873) says R(2,3,11) is not even formally CI, and
LdlP Table 3 gives its support monoid 5 generators; E-364 computed 5 generators and 5 relations. Replacement
text for the research note is in `rounds/145/scholar_lit.md` A.
**(3) (W).** No source states (W) as a whole. Split into six steps (`scholar_lit.md` B): W1 (support via
hypersurfaces, = AB variety) and W5 (axis => finite pd over the other hypersurface) are BJ 1509.07828v1
Def. 2.1 and Thm 3.1; W3 ("Bergh connectedness") is Bergh 0708.3914v1 Thm 3.1, which decomposes the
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
S=<scratch>; for id in 2112.15587v2 math/0611532v1 1509.07828v1 0708.3914v1 1803.06715v2 1205.2552v1; do
  d=$S/src_${id//\//_}; mkdir -p $d; curl -sL https://arxiv.org/e-print/$id -o $d/e.src; done   # gzip of one .tex each, except 2112.15587v2 (tar)
C=workshop/rounds/141/scholar_chain.py
.venv/bin/python -I $C research/literature/sources/2112.08129v2-fosse-combinatorial-tilting-mutation.tex theorem:mainResult=3.1 obs:mutationTriangle=4.2 thm:mutationAssumptions=4.3 lemma:projres=4.5 thm:mutationAssumptions=4.4
.venv/bin/python -I $C $S/src_2112.15587v2/FuchsianNakayamaCategory.tex classification-of-Fuchsian-nakayama-cat=6.3 "conj:257 and 266 and 2311(derived version)=5.7" classification-of-Fuchsian-nakayama-cat=6.4
.venv/bin/python -I $C $S/src_math_0611532v1/ldlp.tex thm:3=3 thm:3=4
.venv/bin/python -I $C $S/src_1509.07828v1/p.tex thm:props=2.2 thm:main=3.1 thm:main=3.2
.venv/bin/python -I $C $S/src_0708.3914v1/p.tex thm3.1=3.1 thm3.1=3.2
.venv/bin/python -I $C $S/src_1803.06715v2/h.tex thm:hypersurfaces=2.1 thm:closed=3.9 thm:closed=3.8
```
All six runs: 0.14 s; 12 MATCH, 6 NO MATCH (the last argument of each run is the planted one, except Fosse's).
Statements: `sed -n` at the lines in the table. Fetched to the scratchpad under the STEERING arXiv permission.

## Prior record

- L1 for monomial parents is E-208 (round 071, "derived, not printed"); the general-I form was the R141
  referee's. New here: the orientation checked against Fosse's printed conventions (C1), and the exact
  hypothesis e_i Lambda e_i = k e_i (C2). C2's extra j = i term is a special case of R-018's mechanism
  (non-simple paths into v on cyclic parents, E-338 (c)); it does not touch the library (E-359 refusal).
- The N_16(8) non-CI fact is E-363/E-364 (computed, and LdlP Thm 3 cited in my R142 notebook). The 2112.15587
  note already has a round-142 parenthesis, but still files N_16(8) under "complete-intersection cases" and
  its caveat bullet repeats the list; the new text says the paper is wrong and why, with LdlP line numbers.
- (W): E-364 marks it UNVERIFIED, from memory. New: the six-way split, three steps matched in LaTeX, two
  derived, and the exact form of "Bergh connectedness" (Thm 3.1, about the completion), which turns the
  referee's "graded, non-complete setting" worry (R142 review l. 30) into the named gap G1.

## Code changed

None. New text files: `workshop/rounds/145/scholar_h023chain.md` (chain + edits for EXPERIMENTS E-360,
HYPOTHESES H-023, the round-141 file), `workshop/rounds/145/scholar_lit.md` (2112.15587 replacement text,
H-033 wording, (W) table). The chair promotes; I edited nothing in `research/`.

## Next

- Chair: the edits listed at the ends of both files; record a literature file for LdlP math/0611532 (owed).
- Theorist (phase 3): referee L1 (four lines) and G1; G1 may have a standard answer (graded modules over a
  positively graded ring with R_0 = k: End is graded-local) -- scholar to find a source next.
- Scholar next: G1 source; AB 2000 / Avramov 1989 are not on arXiv (PDF wanted, standing request).
- Toolsmith: no code change needed for C2 (cyclic refusal already in place); a docstring in
  `isTiltingAtVertex` could name the j = v term as the reason cycles through the vertex are refused.
