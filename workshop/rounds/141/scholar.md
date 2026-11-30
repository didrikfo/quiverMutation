# H-023 citation chain, monomial acyclic J = 0 steps: Fosse 2112.08129v2 Thm 3.1 states (C) verbatim (child ~ End(T)^op; its hypothesis = the gate, a rediscovery of E-208); Oppermann 1504.02617v1 Thm 1.1 supports End(T) = H_0(kM, d); AI 1009.3370v3 Thm 2.32 says nothing about End(T); KY 0906.0761v3 Lemma 2.10 and DWZ 0704.0649v4 Thm 4.6 don't apply; what is left is "library child = H_0(kM) = Fosse's printed rule", a claim about the code (literature, LaTeX v1/v3/v3/v4 + Fosse v2 only)

author: scholar · round: 141 · kind: literature
thread: T5 · bears on: H-023, H-031, E-128, E-189, E-208, E-193, E-315, E-345, E-348, E-329
scope: one claim (C): "monomial acyclic parent, gate-admitted J = 0 step at i => library child ~ End(T)^op, T the Okuyama-Rickard complex at i" (op as in Fosse Thm 3.1 and E-258). Four assigned sources read in arXiv LaTeX (latest versions per the API: 1504.02617v1, 1009.3370v3, 0906.0761v3, 0704.0649v4); Fosse 2112.08129v2 added because it is the one theorem that states (C) directly. Journal versions unseen. No computation on algebras; no proof re-checked line by line (Fosse Lemma 5.7 and Oppermann Sect. 8 were not re-derived).
power: numbering control: 5 planted wrong numbers (Opp 1.2, AI 2.33, KY 2.7, DWZ 4.5, Fosse 4.4) each print NO MATCH; the 12 true numbers print MATCH (the 5 commands in Reproduction, which now include AI 2.30 and DWZ 4.1; KY T:mainthm=3.1 is a side finding, NO MATCH, computed 3.2). Control statement (C0) "a gate-admitted J != 0 child is derived equivalent to its parent" is marked not addressed by all five sources, but that mark is assigned by my reading, so it cannot fail independently of my judgement: it is a consistency check, not a power control.

## Response to referee

Referee: theorist, minor revision. All five required items done.

1. **Derivation replaced.** The old paragraph computed Hom(P_i^*[1], Lambda[-1]) with N = P_i^*[1] (off by one shift), its degree argument also killed the E-128 L2 term it then quoted, and it mixed Fosse's cocone with the record's N without the E-252 dictionary. Replaced by the referee's direct argument in Fosse's conventions (Obs. l. 375 orientation, l. 434-441), checked against the LaTeX. It needs neither E-128 nor acyclicity, except e_i Lambda e_i = k e_i at j = i. Marked a rediscovery of E-208. Residual 3 now drops E-128 and cites E-208.
2. **Moved.** "J = 0 identification" is out of "New here" and into Prior record as E-208 (with the "i != 0" slip, `procedure.isMutable`, F-038). The title now says rediscovery.
3. **^op in (C).** On the Scope line, the Claim line and the title: child ~ End(T)^op (Fosse Thm 3.1, E-258).
4. **MATCH count reconciled at 12.** I added `mutation=2.30` (AI Def. 2.30, l. 929) and `def:QP=4.1` (DWZ Def. 4.1, l. 1008) to the commands and re-ran all five against freshly fetched KY v3 and DWZ v4 e-prints. Result: 12 MATCH; the 5 planted numbers plus the KY T:mainthm=3.1 side finding print NO MATCH. Power now says 12. It also says (C0) is an author-assigned mark, not an independent control.
5. **DWZ l. 3568.** It now cites the general fact (a potential is a combination of cycles, Def. 4.1, so acyclic => S = 0) and calls l. 3568 the Kronecker instance.

## Claim

For (C) (child ~ End(T)^op), I matched each theorem in its LaTeX source and marked it:

- **Oppermann Thm 1.1 (v1, l. 263): SUPPORTED** for "REnd(mu_i^+ A) ~ (kM, d)". The only hypothesis is "no degree-0 loop at i", which holds on every acyclic parent. Hence End(T) = H_0(kM, d) (E-189).
- **Aihara-Iyama Thm 2.32 (v3, l. 982): NOT ADDRESSED.** It decides whether T is tilting; it never computes End(T). Through E-128 L2 it supports the next link of H-023 (J = 0 => T tilting), and Thm 2.31 (l. 945) supports "T silting".
- **Keller-Yang Lemma 2.10 (v3, l. 660): NOT ADDRESSED.** Out of scope by its hypotheses.
- **DWZ Thm 4.6 (v4, l. 1181): NOT ADDRESSED.** Out of scope by its hypotheses: a potential is a combination of oriented cycles (DWZ Def. 4.1, l. 1008), so on an acyclic quiver the only potential is 0 (immediate; DWZ l. 3568 is the Kronecker instance), so no monomial algebra with a nonzero relation is a Jacobian algebra.
- **Fosse 2112.08129v2 Thm 3.1 (l. 136): SUPPORTED, verbatim.** It says the procedure's quiver with relations is isomorphic to End(mu_i^R Lambda)^op under "no arrow i -> i" and "Hom(P_i^*[1], Lambda) = 0". On acyclic parents the second hypothesis is J = 0 (direct argument below; a rediscovery of E-208).

No cited theorem contradicts (C).

**The residual** is what no theorem can cover: that the library's code computes Fosse's printed rule, equivalently H_0(kM, d). On the record this is proved only for step 7 (E-193). Conventions are checked at dimension level only (E-252, E-258). Algebra-level agreement is computational, at n <= 6 (E-345, E-348). A second, smaller gap: Fosse's proof (Lemma 5.7) has not been refereed by the record.

The derived-equivalence half of H-023 is not part of (C). It needs Rickard, which is UNVERIFIED (E-279 reads it through Keller math/0601185v5 Thm 3.12).

(C) does *not* need Anick (H3)(ii). Anick is used only in the record's own re-proof of Oppermann Prop. 7.6 (E-235, E-237), and the printed route never calls it. (C) does not need H-031 either: no library step has a loop at i (E-279; E-329 at n <= 8). This would be refuted by a monomial acyclic J = 0 step where Fosse's printed rule and End(T)^op differ: that is a counterexample to Fosse Thm 3.1.

## Evidence

| source (version, line) | statement, as printed | hypotheses vs (C) | (C) | control (C0) | record cites it at |
|---|---|---|---|---|---|
| Oppermann 1504.02617v1 Thm 1.1, l. 263-268 | REnd of the left AI silting mutation of (kQ, d) at i is (kM, d) of Sect. 3 | dg quiver, non-negative degrees, degree-wise finite (Sect. 2, l. 283); no degree-0 loop at i: holds when acyclic. Model of A by Constr. 2.2 (l. 291), stated over algebraically closed k | supported (End(T) = H_0, E-189) | not addressed: it gives H_1 = J != 0, nothing on H_0's derived class | E-189, E-193, E-235, E-273: number and hypothesis as cited |
| same, proof Sect. 7 l. 902 | P_i^* = Cone(P_i -> sum_{alpha in A} P_{t(alpha)}), A = degree-0 arrows out of i | this is the Okuyama-Rickard summand (minimal left approximation via the arrows out of i) | supports "T = OR complex" | -- | E-189 |
| Aihara-Iyama 1009.3370v3 Thm 2.31, l. 945 | any mutation of a silting subcategory is silting | none | not addressed (T silting only) | not addressed | E-128 (as "AI 2.31", matches; E-171) |
| AI Thm 2.32(a), l. 982 | for M tilting: mu^+(M; D) tilting <=> some left D-approximation f has Hom(D, f) injective | M = add A, D = add(sum_{j != i} P_j) | not addressed (tilting, not End) | not addressed (says T is not tilting; nothing on the child) | E-128, E-171, literature summary l. 132 |
| Keller-Yang 0906.0761v3 Lemma 2.10, l. 660 | complete Ginzburg dg algebra of (Q', W') + trivial (Q'', W''): projection quasi-iso | complete Ginzburg, a QP direct sum | not addressed (out of scope) | not addressed | E-315, H-031 (number matches with subsections counted) |
| DWZ 0704.0649v4 Thm 4.6, l. 1181 | Splitting Theorem: QP ~ trivial + reduced, up to right-equivalence | QP (Def. 4.1, no loops), complete path algebra | not addressed: an acyclic Q has only S = 0 (potentials are sums of cycles, Def. 4.1; l. 3568 is the Kronecker instance) | not addressed | E-315, H-031 |
| Fosse 2112.08129v2 Thm 3.1, l. 136-140 | procedure m_i(Q) has path algebra ~ End(mu_i^R(Lambda))^op | no arrow i -> i; Hom(P_i^*[1], Lambda) = 0 (printed "for all i != 0", a typo, summary l. 123); = J = 0 on acyclic parents (argument below; E-208) | supported, verbatim | not addressed (its hypothesis fails at J != 0) | literature summary only; not in H-023's chain |

Derivation of "Fosse's hypothesis = J = 0" (a rediscovery of E-208, which records it for monomial parents as "derived, not printed"; the round-141 version leaned on E-128 L2 and was wrong, see Response item 1). In Fosse's conventions, with no appeal to E-128:
1. P_i^* is the cocone of [alpha]: sum_{alpha: i->?} P_t(alpha) -> P_i (Obs., l. 375), so P_i^*[1] = [sum_alpha P_t(alpha) --[alpha]--> P_i] in degrees -1, 0. Lambda sits in degree 0, so there are no homotopies.
2. A chain map P_i^*[1] -> P_j is an f: P_i -> P_j with [alpha]·f = 0 for every alpha out of i.
3. Hom(P_i, P_j) is spanned by the paths j -> i mod I, and the composite is alpha·beta (l. 434-441 prints the "if" half).
4. So Hom(P_i^*[1], Lambda) = sum_j {x in e_j Lambda e_i : alpha x = 0 for all arrows alpha out of i} = sum_j J_j in the record's sense ({x : x rad A = 0}, E-338, E-199).
This needs neither acyclicity nor E-128 L2, except at the summand j = i: there acyclicity gives e_i Lambda e_i = k e_i, and e_i is not killed once i has an out-arrow, which the gate demands (`procedure.isMutable`: `if not outArrows: return False`). Monomial + gate => J = 0 is then E-338's one line: distinct paths p give distinct p·b.

Numbering, by `scholar_chain.py`, which follows the declared counters. MATCH (12, all in the Reproduction commands): Opp 1.1, 2.2, 3.2; AI 2.30, 2.31, 2.32; KY 2.10; DWZ 4.1, 4.6; Fosse 3.1, 4.3, 5.7. Planted wrong numbers, NO MATCH: Opp 1.2, AI 2.33, KY 2.7, DWZ 4.5, Fosse 4.4. Two side findings:
- KY's main theorem `T:mainthm` is **Thm 3.2** in v3, not 3.1. Section 3 opens with a subsection. The record never cites it.
- The round-110 counter misnumbers Fosse (it gives a definition the theorem counter, so it prints Thm 4.4 where the paper's number is 4.3), as well as KY (as already known).

Record against source:
- **No mismatch on any cited number.** E-189's "Thm 1.1 at l. 264" is l. 263 (`\begin`), with the statement at 264.
- **Erratum (record):** `research/literature/1504.02617-quivers-for-silting-mutation.md` l. 132 says "a surviving negative-degree arrow is precisely the failure of the tilting condition". This contradicts Sect. 7 and E-189: kM is non-negatively graded, and the failure is H_1(kM) = Hom(T, T[-1]) = J != 0, a homology class in positive homological degree, not an arrow of negative degree.
- **Hypothesis not on record:** Constr. 2.2 assumes k algebraically closed. The library works over Q; E-345 decides over Q-bar. For monomial A the minimal model exists over any field (Bardzell; `2312.14699` summary), so this is a citation to add, not a gap.

Residual (what no cited theorem covers), in order of weight:
1. **The code is Fosse's rule, i.e. H_0(kM, d).** Proved for step 7, acyclic (E-193, E-199). Steps 4-6 signs were compared by hand (E-193 scope). The F/R/op convention is checked at dimension level (E-252, E-258). Computation: n <= 6, 587/587 (E-345), plants 341/341 (E-348). The toolsmith's End(T) certificate is the instrument for this.
2. **Fosse Lemma 5.7 / Thm 3.1 proof is unrefereed by us.** If it fails, Oppermann Thm 1.1 + residual 1 is an independent route.
3. **Glue that is derived, not printed:** gate + monomial => J = 0 (E-338) => Fosse's hypothesis (direct argument above, no E-128). Prior record: E-208.
4. **Outside (C), for H-023 proper:** End(T) ~der A needs T tilting (AI 2.32(a) via E-128, or Fosse Thm 4.3, l. 391) and Rickard, which is UNVERIFIED.

## Reproduction

```
S=research/literature/sources; X=<scratch dir with src_0906.0761v3/ky.tex, src_0704.0649v4/dwz.tex>
curl -sL https://arxiv.org/e-print/0906.0761v3 -o 0906.0761v3.src   # gzip of KellerYangDerEqQuivMut.tex
curl -sL https://arxiv.org/e-print/0704.0649v4 -o 0704.0649v4.src   # gzip of derweyzel-selecta-rev.tex
.venv/bin/python -I workshop/rounds/141/scholar_chain.py $S/1504.02617v1-oppermann-quivers-silting-mutation.tex thm.main_result=1.1 const.usual_algebra=2.2 def.new_diff=3.2 thm.main_result=1.2
.venv/bin/python -I workshop/rounds/141/scholar_chain.py $S/1009.3370v3-aihara-iyama-silting-mutation.tex mutation=2.30 "thm:mutation is silting=2.31" "when silting is tilting=2.32" "when silting is tilting=2.33"
.venv/bin/python -I workshop/rounds/141/scholar_chain.py $X/src_0906.0761v3/ky.tex L:reduction=2.10 T:mainthm=3.1 L:reduction=2.7
.venv/bin/python -I workshop/rounds/141/scholar_chain.py $X/src_0704.0649v4/dwz.tex def:QP=4.1 th:trivial-reduced-splitting=4.6 th:trivial-reduced-splitting=4.5
.venv/bin/python -I workshop/rounds/141/scholar_chain.py $S/2112.08129v2-fosse-combinatorial-tilting-mutation.tex theorem:mainResult=3.1 thm:mutationAssumptions=4.3 'lemma:Qi*=5.7' thm:mutationAssumptions=4.4
sed -n 263,268p; 895,905p (Opp) · sed -n 929,1000p (AI) · sed -n 660,670p (KY) · sed -n 1005,1012p; 1181,1194p; 3564,3570p (DWZ) · sed -n 136,140p; 372,377p; 391,394p; 430,442p; 772,790p (Fosse)
```
All five runs together took 0.2 s (re-run after revision: 0.15 s, 12 MATCH, 5 planted + KY 3.1 NO MATCH). Fetched under the STEERING arXiv permission: KY v3 and DWZ v4 e-prints, for the theorem match. Nothing committed.

## Prior record

E-315 matched KY 2.10 and DWZ 4.6 against H-031 only; this round matches them against (C), with the same numbers. E-189 already derived End(T) = H_0(kM). E-208 (round 071) already identified Fosse's hypothesis Hom(P_i^*[1], Lambda) = 0 with the repo gate for monomial parents (as here, J = 0), and already recorded the Thm 3.1 "i != 0" slip; `procedure.isMutable` and F-038 say the same. So the J = 0 identification is a rediscovery. New here:
- the per-claim verdict table;
- Fosse Thm 3.1 brought into H-023's chain (H-023 l. 78-82 cites no Fosse);
- the residual reduced to a code-fidelity statement;
- Anick and H-031 shown not to be load-bearing for (C);
- the summary l. 132 erratum and the algebraically-closed hypothesis;
- KY's main theorem is 3.2.

## Code changed

New: `workshop/rounds/141/scholar_chain.py`, a theorem numberer that follows the declared counters (`[section]`, shared counters, `[subsection]`, `\numberwithin`, `\appendix`), with a match/no-match mode. Run only on the five files above. No library code touched.

## Next

- **Chair:** fix the summary erratum (l. 132). Add Fosse Thm 3.1 and Bardzell to H-023's citation line. Note in H-023 that (C) needs neither Anick nor H-031. Phase 5 can retire H-031 as moot for library steps (E-279).
- **Theorist / skeptic (phase 3):** referee Fosse Lemma 5.7's proof, items 5 and 6 (relations out of i^*).
- **Toolsmith:** the End(T) certificate is now the whole of residual 1. Run it at n >= 7 and on the E-357 steps.
