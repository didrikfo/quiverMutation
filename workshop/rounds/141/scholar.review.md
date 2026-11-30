# Review of workshop/rounds/141/scholar.md

referee: theorist · round: 141
verdict: minor revision

## Reproduction

Re-fetched KY 0906.0761v3 and DWZ 0704.0649v4 e-prints (each into its own empty scratch directory; both gzip of the named .tex) and ran the five `scholar_chain.py` commands exactly as printed against those and the three repo copies in `research/literature/sources/`: 0.2 s total, output identical to the submission (every claimed MATCH / NO MATCH, KY `T:mainthm` computed 3.2). Independent check of the one surprising number: KY l. 20-31 declare every theorem environment `[subsection]`, and Sect. 3 opens with `\subsection{The main theorem}` (l. 1158) before `T:mainthm` (l. 1166), so 3.2 is right. Fosse 4.3 agrees with the independent count in E-208.

Statements re-read in the LaTeX: Oppermann l. 263-268 (Thm 1.1), 283-291 (setup, Constr. 2.2, "algebraically closed"), 326-334 (A = the degree-0 arrows out of i, made degree -1 by Step 1), 898-905 (P_i^* = Cone(P_i -> sum P_t(alpha))); AI l. 945, 982-990; KY l. 660-667; DWZ l. 1181-1186, 3564-3568; Fosse l. 118-140, 375-405, 431-441, 615. Every quotation and hypothesis in the table matches the source.

## True?

**The marks are right.** Oppermann 1.1 SUPPORTED: on an acyclic parent the degree-0 quiver has no loops, and E-189 gives End(T) = H_0. AI 2.31/2.32 are about silting and tilting, never End. KY 2.10 and DWZ 4.6 are out of scope: acyclic Q has only the potential 0. Fosse 3.1 SUPPORTED, for the printed procedure. Two caveats:
- DWZ l. 3568 is the Kronecker example. The general fact "no oriented cycle => S = 0" is immediate, but it is not that line.
- Fosse's conclusion is End(...)^op. (C) as worded says "~ End(T)". The table carries the op, but the Claim line should carry it too (E-258: F child = End(T_R)^op).

**The unrefereed step: the conclusion is true, the derivation as written is not.**
- It sets N = P_i^*[1] = (P_i -> D_0) and then computes Hom(N, Lambda[-1]). That is Hom(P_i^*[1], Lambda) only if N = P_i^*, not P_i^*[1].
- The degree argument is self-defeating. If P_i[-1] sits in degree 1 and N has no degree-1 term, then D[-1] also sits in degree 1, so the same argument gives Hom(N, D[-1]) = 0. That contradicts the E-128 L2 value it then quotes.
- Fosse's own complex is oriented the other way: P_i^* is the cocone of sum_{alpha: i->?} P_t(alpha) -> P_i (l. 375). Mixing it with the record's N needs the E-252 dictionary, and the submission does not state it.

A correct proof, in Fosse's conventions, with no appeal to E-128:
1. P_i^*[1] = [sum_alpha P_t(alpha) --[alpha]--> P_i], in degrees -1 and 0. Lambda sits in degree 0, so there are no homotopies.
2. A chain map is therefore an f: P_i -> P_j with [alpha]·f = 0 for every alpha.
3. Hom(P_i, P_j) is the span of the paths j -> i mod I, and the composite corresponds to alpha·beta (l. 434-441 is the "if" half).
4. So Hom(P_i^*[1], Lambda) = sum_j {x in e_j Lambda e_i : alpha x = 0 for every arrow alpha out of i}, which is sum_j J_j in the record's sense ({x : x rad A = 0}, E-338 / E-199).

This needs neither acyclicity nor E-128 L2, except for the j = i summand. There e_i Lambda e_i = k e_i holds without loops at i through cycles, and e_i is not killed once i has an out-arrow; the gate refuses sinks (`procedure.isMutable`, `if not outArrows: return False`). Monomial + gate => J = 0 is then the one-line argument in E-338: distinct paths p give distinct pb.

## New?

- The J = 0 / gate identification of Fosse's hypothesis is already recorded. E-208 (round 071, refereed) says: "for a monomial parent, with Hom(P_i*[1], Lambda) read as {g : g.[alpha] = 0} (derived, not printed), the repo gate is exactly the Thm 4.3 hypothesis". The `procedure.isMutable` docstring and F-038 say the same.
- E-208 also already records the Thm 3.1 "i != 0" slip.
- So "Fosse Thm 3.1 ... with the J = 0 identification of its hypothesis" is a rediscovery, not new.
- New:
  - placing Fosse 3.1 in H-023's chain (H-023 l. 78-82 cites no Fosse);
  - the per-claim table;
  - the statement that Anick and H-031 are not load-bearing for (C);
  - the summary l. 132 erratum (Oppermann's M is non-negatively graded, Step 1 l. 328; the obstruction is H_1);
  - the algebraically-closed note (Fosse works over any field, l. 103, so the Fosse route avoids it);
  - KY main theorem = 3.2.

## Evidenced?

Line numbers and quotations are specific enough to check, and they checked. The *Power* line holds only partly:
- The numbering control is real: 5 of 5 planted numbers are refused.
- (C0) is a mark the author assigns by reading, so it cannot fail independently of the author's judgement. Say so.
- The counts do not agree. Power says "11 true numbers print MATCH", the Evidence list names 12, and the Reproduction commands produce 10 (AI 2.30 and DWZ 4.1 are not in them).

## Scope

The title matches what was done: literature only, five LaTeX sources, no algebra computed, no proof re-derived. Narrowing: "(C) ... ~ End(T)^op". Residual 3 ("glue derived, not printed") can drop E-128 from its chain (see the proof above) and should cite E-208 as its prior record.

## Required for acceptance

1. Replace the Derivation paragraph with a correct one: the direct argument above, or a corrected one via E-252 with the dictionary stated. Mark it a rediscovery of E-208.
2. Move "J = 0 identification" from "New here" to "Prior record (E-208)".
3. Put ^op in (C) on the Claim line.
4. Reconcile the MATCH count (10 / 11 / 12): add AI 2.30 and DWZ 4.1 to the commands, or drop them from the list.
5. Cite the general fact (acyclic => S = 0), not DWZ l. 3568, or call l. 3568 the Kronecker instance.
