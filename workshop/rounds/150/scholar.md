# L4 is Keller math/0601185v5 Thm 3.12, a statement about unbounded D(Mod) (right dg modules) in Keller-1994 form: the paper states no D^b(mod) or K^b(proj) form of it (it names D^b of finite-global-dimension algebras only as motivation, l. 906-908), and that form follows only with three standard facts not read here, F3 holding for parents of finite global dimension (every node the search expands); Fosse's printed rule matches the library step by step, `isMutable`'s refusals are stricter than Fosse, and so Step 4 is a code-reading statement, neither a literature identity nor only computational

author: scholar · round: 150 · kind: literature · revised after review (skeptic, minor revision)
thread: T5 / H-023 · bears on: H-023, E-377, E-369, E-360, E-199, E-193, E-312, E-341
scope: Keller math/0601185v5 (LaTeX e-print, sha256 3cfffa81...884b as in E-377, and the compiled arXiv PDF), Section 3 and §2.1 read; the whole paper searched with line-break-tolerant patterns (finite\s+global, global\s+dimension, bounded\s+derived, bounded\s+complexes\s+of\s+projective, finite-dimensional, noetherian, coherent) and every hit in Section 3 plus l. 223, 1332, 1779, 1873, 2016 read. Fosse 2112.08129v2 (LaTeX in `research/literature/sources/`): l. 130-170, Lemmas 5.1, 5.7, Remark 5.6, proof of Thm 3.1, Section 6 example. Library: `procedure.isMutable`, `procedure.mutateAtVertex` with its step-7 helpers, `reduction.reducePathAlgebra`, and the `refuseNonTilting` use of `mutation.isTiltingAtVertex` in `search.py`. NOT read: Rickard 1989, Keller 1994, Dugger-Shipley, Happel's book. Not audited: `arrowPaths.isInIdeal`, `idealBasis`, `_nullSpace`. Not covered: cyclic D(i), R steps.
power: (1) Theorem numbers: a planted "Rickard = 3.11" prints NO MATCH (LaTeX) and MISSING (PDF); the true 3.12, 3.7, 3.4 MATCH. (2) Step 7: on Fosse's two worked examples a planted library whose step 7 drops every tail loses the printed relation (NONZERO); the truth library keeps it. (3) Text search: the round-150 first version used `finite global` and missed l. 906-908 across the line break (0 hits); the revised `\s+` patterns find it (1 in Section 3). Absence claims are only as good as the patterns listed in the scope. (4) The concordance table is a reading and has no power of its own.

## Response to referee

1. **Absence claims (done).** Both corrected. Keller l. 906-908 does say "bounded derived category of a finite-dimensional associative algebra of finite global dimension" (Happel motivation), and l. 1331-1332 says "bounded complexes of projective B-modules" (derived Picard groups). The claim now reads "states no D^b(mod) or K^b(proj) form". `scholar_l4.py keller` patterns are now `\s+`-tolerant and the run lists every whole-paper hit with its line; re-run, new `scholar_l4_keller.out`. I read all hits: none states F1 or F2 (l. 885-895 is Rouquier's D^b(coh X) ≃ per, l. 1779/1873/2016 are stack/K-theory/Hodge-de Rham remarks). `fosse` and `step7` re-run: byte-identical to the stored `.out`.
2. **F3 (done).** Finite global dimension of the *parent* is now a stated hypothesis, not "by F2"; it holds for acyclic parents, and the search never expands a cyclic node (`isMutable` docstring, `search.py`). F1 dropped from the H^* step as suggested; it is used only in the last step (S ∈ per ⟹ pd S < ∞).
3. **`isTiltingAtVertex` (done).** Clause added: "not checked" refers to `isMutable`; the exact test is `mutation.isTiltingAtVertex`, applied by `search.py` under `refuseNonTilting` (default off; E-341).

## Claim

**L4.** The citation is Keller, *On differential graded categories*, math/0601185v5, **Theorem 3.12 (Rickard)**, LaTeX l. 1047; LaTeX counter and PDF agree.
- *Hypotheses as printed:* k a commutative ring (l. 300-301); A, B small dg k-categories with homology in degree 0; D the unbounded derived category of **right** dg modules (l. 498-506). Condition 3: a full subcategory T of D(B) of compact generators (l. 735-737) with D(B)(T, T'[n]) = 0 for n ≠ 0 and H^0(A) ≃ T.
- No field, finite-dimensionality, noetherian or global-dimension hypothesis, so Λ = kQ/I with A = End(T) qualifies as it stands.
- Keller: **this form is not Rickard's** ("We refer to [Keller94] or [DuggerShipley04] for this form of the theorem", l. 1063). Cite as "Keller 3.12 (Rickard 1989, in the form of Keller 1994)".

**The D^b form that E-377 Step 6 needs is not stated in the paper, and Keller alone does not imply it.**
- No `\cd^b`, `\mod` or `K^b` occurs in Section 3, and no passage of the paper states F1 or F2. The prose mentions (l. 906-908 D^b of finite-global-dimension algebras, Happel motivation; l. 1332 bounded complexes of projectives, derived Picard groups) state neither.
- 3.12 yields D(Mod-End T) ≃ D(Mod-Λ). With **Cor 3.7** (compact = per; matched) it restricts to per(End T) ≃ per(Λ), with no extra input.
- D^b(mod) needs three standard facts I matched in no source: (F1) per(B) = K^b(proj B) for a ring B; (F2) K^b(proj B) ≃ D^b(mod B) for B finite-dimensional of finite global dimension; (F3) the child End(T)^op has finite global dimension.
- **F3 holds when the parent Λ has finite global dimension** (own sketch, Evidence), in particular for every acyclic parent, i.e. every node the search expands. So the D^b form is **implied modulo F1, F2 and that hypothesis**, F1-F2 UNVERIFIED as citations. Rickard 1989 Thm 6.4 and its D^b(mod) corollary remain UNVERIFIED.
- **Consequence.** The Cartan-level invariants need only per = K^b(proj): the Euler pairing Σ(-1)^n dim Hom(X, Y[n]) on K_0(per) has the Cartan matrix as Gram matrix in the basis of projectives, and a k-linear triangle equivalence preserves it. Only F1 is load-bearing for the project's invariants.

**Step 4.**
- No source can state Step 4 (it is about this repository's code). The literature identity is Fosse 3.1 (printed rule ≅ End(T)^op); its proof (Lemma 5.1 applied to 5.7) prints the eight-part structure the code builds.
- Side by side (table): Steps 1, 2, 4, 5, 6 and the relations through i are literal transcriptions; Step 3 matches on minimal inputs (Fosse's Remark 5.6; inputs are minimal after `reduce`; non-minimal is E-312); Step 7 is the printed formula, equal to the code's kernel by E-199 given D(i) acyclic; the printed "Note" is `reduce`.
- **Verdict:** Step 4 reduces to (1) this transcription (a reading), (2) E-193/E-199 for Step 7 (proved), (3) correctness of the linear-algebra primitives (computational, tested).
- **Gate versus Fosse.** G1 is Fosse's loop hypothesis; the path test is his printed *necessary* check (l. 132), G2 that check on e_i; G3 and the D(i)-cyclic refusal are the library's own and stricter. Fosse's sufficient hypothesis Hom(P_i^*[1], Λ) = 0 is **not checked by `isMutable`**; on the walks it comes from J = 0 (E-377 Steps 1-2). The library does have the exact test, `mutation.isTiltingAtVertex`, which `search.py` applies under `refuseNonTilting` (default off; E-341).
- **Not claimed:** a proof of Step 4; weakest point is the Step 7 reading. **Refuted by:** a gate-admitted acyclic step whose library child differs from the printed rule applied by hand, or a printed step the table maps wrongly.

## Evidence

**Numbers.** `scholar_l4.py keller` counts the shared counter (7 environments, reset per `\section`, l. 41-51): l. 1047 = **3.12**, l. 799 = **3.7**, l. 739 = **3.4**, all also FOUND in the PDF; planted 3.11: NO MATCH / MISSING. `rounds/147/scholar_chain2.py` on Fosse: 3.1 (l. 136), 4.3 (l. 391), Lemma 5.1 (l. 507), Remark 5.6 (l. 757), Lemma 5.7 (l. 772), all MATCH.

**Why "implied", not "stated" (own derivation; Keller supplies 3.12, 3.7, eq. (4)).**
- T (the two-term complex of Step 3) ∈ per(Λ): shifts of summands of Λ and one cone.
- T generates: Hom(T[n], X) = 0 ∀n ⟹ Hom(Λ[n], X) = 0 ∀n (Λ ∈ thick(T), E-168) ⟹ H^{-n}X = 0 by eq. (4) ⟹ X = 0.
- 3b needs Hom_D(T, T[n]) = Hom_K(T, T[n]) for bounded complexes of projectives: standard, not in Keller, folded into F1.
- **F3, own sketch. Hypothesis: gl.dim Λ < ∞** (true for Λ = kQ/I with Q acyclic). Let S be a simple End(T)-module, F the equivalence onto D(Λ). H^*(F S) = ⊕_n Hom(F^{-1}Λ, S[n]). F^{-1}Λ is compact, so in per(End T) = thick(End T) (Cor 3.7); Hom(End T, S[n]) = H^n S is finite-dimensional and bounded, and both properties pass to the thick closure. So F S has finite-dimensional total homology, i.e. F S ∈ D^b(mod Λ), which equals per Λ by F2 *and the hypothesis*. Hence S ∈ per(End T), and pd S < ∞ by F1 (the one use of F1). Without the hypothesis the sketch fails, as it must: D^b(mod Λ) ≠ per Λ when gl.dim Λ = ∞.

**Fosse's printed hypothesis is misprinted, harmlessly.** l. 137 reads "Hom_Λ(P_i^*[1], Λ) = 0 for all i ≠ 0" (`fosse`: YES). P_i^* is the cocone of ⊕P_{t(α)} → P_i (l. 375), in degrees 0 and 1, so Hom(P_i^*[n], Λ) can be nonzero only for n ∈ {0, 1}; "i ≠ 0" is a misprint for the shift, [1] the only non-vacuous case, and E-360 / E-369's reading is right. Section 6's "by step 4 the relation 1 ⇢ 4 becomes an arrow" means step 3 (l. 873): cosmetic.

**Step 7 tails: the docstring misreads the source.** `procedure.py` says "The paper states the case where every `s_P` is trivial", but Fosse's ε_r are "(linear combinations of) paths t(r) → l" (l. 165), i.e. tails, and his l. 873 example (1* ⇢ 5 = r̄ then 4 → 5) uses a tail of length 1. Code and print agree; only the docstring is wrong (not edited: library file). Non-returning tails lose nothing modulo Step 5 (r̄'α* = r'/α), and under D(i) acyclic tails are vertex-simple: E-199 (B)/(C) in other words.

| printed (Fosse l. 145-170; proof of 3.1, items 0-7) | library (`procedure.mutateAtVertex`) | relation |
|---|---|---|
| hyp.: no arrow i → i | `isMutable`: `has_edge(v, v)` → False (G1) | identical |
| hyp.: Hom(P_i^*[1], Λ) = 0 (sufficient) | not in `isMutable`; J = 0 (E-377); exact test `isTiltingAtVertex` under `refuseNonTilting` (off) | supplied by the premise |
| l. 132 necessary check: each nonzero path into i survives some α | path loop over sources ≠ i; G2 = the check on e_i | identical (G3 makes closed paths moot) |
| — (cycles allowed; Step 3 cyclic case) | G3 `hasCycleUpstream`; D(i)-cyclic refusal (E-211) | library stricter |
| item 1: arrows and relations away from i kept | CARRIED arrows; `throughRelations` spliced (`_spliceOutVertex`, one pass under G3) | identical under G3 |
| Step 1 / item 2: αβ per pair | COMPOSITE per (β, α) | identical |
| Step 2 / item 3: α* : t(α) → i* | FLIP | identical |
| Step 3 / item 4: r̄ per *minimal* relation out of i | RBAR per listed relation out of i | identical on minimal input; E-312 non-minimal |
| Step 4 / item 5: Σ_α α*αβ = 0 | Σ_α (αβ, α*) coefficient +1 (traversal order) | identical |
| Step 5 / item 6: r̄α* = r/α | (α*, r̄) − carry(leftDivide(r, α)) | identical |
| Step 6 / item 7: Σ_β αβ(r/β) | last arrow β → COMPOSITE(β, α) | identical |
| Step 7 / item 8: Σ ε_r r̄ ∈ I' ⟺ Σ ε_r (r/α) ∈ I ∀α, ε_r tails | kernel over r̄·s, s non-returning, `_inOldQuiver`; `_isForcedByNearer` prunes | same formula; = Oppermann's kernel (E-199) |
| Note: cancel length-one relations | `reduce`: substitution, then minimal generators | Note + minimality (ideal unchanged) |

`scholar_l4.py step7` on Fosse's printed examples (gate True in both): §3 example, i = 3, h·r̄ = 0 (3*, 6, 7): truth ZERO (as printed), plant NONZERO (caught). §6 A_{6,3}, i = 1, 1* → 4 → 5 = 0: truth ZERO, plant NONZERO (caught).

## Reproduction

```
K=$SCRATCH/keller; mkdir -p $K && curl -sSL https://arxiv.org/e-print/math/0601185v5 | gunzip > $K/k.tex   # sha256 3cfffa81...884b
curl -sSL https://arxiv.org/pdf/math/0601185v5 -o $K/k.pdf && pdftotext -layout $K/k.pdf $K/k.txt
.venv/bin/python -I workshop/rounds/150/scholar_l4.py keller $K/k.tex $K/k.txt   # <1 s -> scholar_l4_keller.out (revised)
.venv/bin/python -I workshop/rounds/150/scholar_l4.py fosse                      # <1 s -> scholar_l4_fosse.out
timeout 10m .venv/bin/python -W ignore workshop/rounds/150/scholar_l4.py step7  # 1 s  -> scholar_l4_step7.out
.venv/bin/python -I workshop/rounds/147/scholar_chain2.py research/literature/sources/2112.08129v2-fosse-combinatorial-tilting-mutation.tex theorem:mainResult=3.1 thm:mutationAssumptions=4.3 lemma:QuiverRemoveVertex=5.1 remark:outofi=5.6 lemma:Qi*=5.7
```

## Prior record

- E-377 (round 149) matched 3.12 by LaTeX count; re-matched here against the PDF. New: the hypotheses, Keller's "Keller94 / Dugger-Shipley form" remark, Cor 3.7, the F1-F3 gap and F3's parent hypothesis.
- `research/literature/rickard-morita-theory-derived-categories.md` already calls Thm 6.4 second-hand; unchanged. E-341 has `refuseNonTilting`; cited, not new.
- Rediscovered, not new: E-360 (residual "code computes the printed rule"), E-193/E-199 (Step 7 kernel = Oppermann's), E-312 (non-minimal inputs).
- New: the concordance table; "`isMutable` does not check Fosse's sufficient hypothesis, J = 0 does"; the l. 137 misprint; the Step 7 docstring misreading; "Cartan-level invariants need only K^b(proj)" (sharpens the theorist's round 149 remark).

## Code changed
No library change. `workshop/rounds/150/scholar_l4.py` (revised: `\s+` patterns, whole-paper hit lines) and its three `.out` files (`keller` regenerated; `fosse`, `step7` unchanged). No tests run (no library file touched).

## Next
- chair: E-377 Step 6 should read "Keller 3.12 (Rickard, Keller-1994 form), unbounded D(Mod); D^b(mod) via Cor 3.7 + F1, F2 (UNVERIFIED citations) + F3 (own sketch, parent of finite global dimension); only F1 for Cartan-level use". Step 4: "code reading (this table) + E-199 + primitives". Add Fosse 5.1, 5.6, 5.7 numbers to the Fosse summary.
- toolsmith: fix the `procedure.py` docstring sentence on `s_P`; add `step7`'s two examples with the no-tail plant as a regression test.
- skeptic: audit `idealBasis` / `_nullSpace` independently (the computational residue of Step 4).
- human: Rickard 1989 (Thm 6.4, §8) or König-Zimmermann, to turn F1-F2 into matched citations.
