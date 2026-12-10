# Review of workshop/rounds/150/scholar.md

referee: skeptic · round: 150
verdict: minor revision

## Reproduction

I re-ran all five commands, with the downloads going to the scratchpad instead of /tmp. Total time was under 5 s, plus the fetch.
- The e-print sha256 is `3cfffa81…884b`, the same as E-377.
- `keller`, `fosse` and `step7` give output **byte-identical** to `scholar_l4_keller.out`, `scholar_l4_fosse.out` and `scholar_l4_step7.out` (checked with `diff`).
- `rounds/147/scholar_chain2.py` gives all five Fosse numbers MATCH: 3.1, 4.3, 5.1, 5.6 and 5.7.

I also read the cited lines by hand:
- Keller: l. 300-301, 498-506, 733-740, 1040-1066.
- Fosse: l. 125-172, 375, 396-405, 441, 873.
- Library: `procedure.isMutable` and the module docstring.

## True?

The main claims hold:
- **3.12 and its hypotheses.** It is 3.12, with exactly the hypotheses printed: k a commutative ring, right dg modules, unbounded D, and condition 3 as stated. Keller's own sentence "We refer to [Keller94] or [DuggerShipley04] for this form of the theorem" is at l. 1063.
- **The l. 137 hypothesis.** Fosse defines P_i^* as the cocone of ⊕P_{t(α)} → P_i (l. 375). It therefore sits in degrees 0 and 1, P_i^*[1] has P_i in degree 0 (consistent with l. 441), and Hom(P_i^*[n], Λ) can be nonzero only for n ∈ {0, 1}. The l. 137 reading is right: "i ≠ 0" is a misprint for the shift, and [1] is the only non-vacuous case.
- **The docstring.** Fosse's ε_r are "(linear combinations of) paths t(r) → l" (l. 165), so his Step 7 already includes the tails, and the docstring sentence on `s_P` misreads it. The l. 873 "step 4" is indeed step 3.
- **The table.** I attacked it and found no printed step it maps wrongly.
  - G2 is the `outArrows` emptiness test. The path loop skips `sourceVertex == vertex`, so "G2 = the check on e_i" is accurate.
  - Under G3 no relation can end at i after passing through i, so Step 6's "last arrow β" is unambiguous.
  - Step 1 adds αβ even when αβ ∈ I. That case becomes a length-one relation removed by the Note / `reduce`, as the table says.

Errors and gaps, none of them load-bearing:
1. **"Section 3 contains no … 'global dimension'" is false.** Keller l. 906-908 (Section 3 = l. 490-1200) reads: "the bounded derived category of a finite-dimensional associative algebra of finite\nglobal dimension". The script's `finite global` pattern misses it because of the line break. The passage is Happel motivation and states neither F1 nor F2, so the conclusion stands, but the grep has a blind spot that the Power line does not disclose.
   Similarly, "the whole paper never mentions K^b(proj)" is true only of the notation. l. 1331-1332 has "bounded complexes of projective B-modules" (derived Picard groups, no F1 statement).
2. **F3 sketch.** It says "D^b(mod Λ) = per Λ (Λ has finite global dimension, by F2)". F2 does not give finite global dimension of the parent; it uses it. Finite global dimension of the parent is a separate hypothesis. It holds for acyclic parents, and those are the only nodes the search expands (`isMutable` docstring), but it must be stated.
   The sketch also over-concedes. Finiteness of H^*(FS) needs only F^{-1}Λ ∈ per(End T) = thick(End T), plus the fact that Hom(End T, S[n]) = H^n S is finite and bounded, and both pass to the thick closure. F1 is not needed for that step.
3. **"Fosse's sufficient hypothesis is not checked by the gate."** This is true of `isMutable`. The library does have the exact test, `mutation.isTiltingAtVertex`, used by `search.py` under `refuseNonTilting` (off by default; E-341). The text should say so, or the sentence reads as "the library never checks it".

## New?

Grepped `research/` for: `0601185`, `Keller94`, `Dugger`, `K^b`, `Corollary 3.7`, `concordance`, `s_P`, `misprint`, `vacuous`, `degrees 0 and 1`.
- E-377 has the 3.12 number by count. E-369 L1 has Hom(P_i^*[1], Λ) = J ⊕ S_i.
- `literature/rickard-morita-theory-derived-categories.md` gives the K^b(proj) form second-hand.
- Not recorded anywhere, and new:
  - Keller's hypotheses and his "Keller94 / Dugger-Shipley form" remark;
  - Cor 3.7 and the F1-F3 gap;
  - the concordance table;
  - the l. 137 misprint analysis;
  - the docstring misreading.

The rediscoveries (E-193/E-199, E-312, E-360) are declared as such.

## Evidenced?

Yes for the numbers: two plants, LaTeX and PDF, reproduced exactly. The step-7 plant is a real power check, though it covers only two examples. Power (3) honestly says the table has no power of its own. The Power line holds, apart from the undisclosed line-break blind spot in item 1 above.

## Scope

The title matches what was checked, except the Section 3 absence claim, which should read "Section 3 **states** no D^b(mod) or K^b(proj) form of 3.12 (it mentions D^b of finite global dimension algebras once, l. 906-908, as Happel motivation)".

## Required for acceptance

1. Correct the two absence claims as in item 1 (cite l. 906-908 and l. 1331-1332). Make the `finite global` pattern whitespace-tolerant (`finite\s+global`) and re-run `keller`.
2. In the F3 sketch, state finite global dimension of the parent as a hypothesis (it holds for acyclic parents, all that the search expands), not "by F2". Optionally drop F1 from the H^* step.
3. Add one clause: the exact test `isTiltingAtVertex` exists (`refuseNonTilting`, default off), so "not checked" refers to `isMutable`.
