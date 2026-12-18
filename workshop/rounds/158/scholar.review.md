# Review of workshop/rounds/158/scholar.md

referee: skeptic · round: 158
verdict: accept

## Reproduction

- `timeout 5m .venv/bin/python -m pytest -q tests/test_cyclic_warning.py`: 7 passed, 0.87 s. Matches.
- `grep -rnE "allowCyclic" quivermutation/`: the only hits are the signature (procedure.py l. 291, default `False`), the docstring (l. 298, 303), the guard (l. 323) and the error message (l. 328). `grep -rnE "mutateAtVertex\(" quivermutation/` gives exactly the four call sites claimed (mutation.py l. 41; procedure.py l. 771, 773, 799), none passing `allowCyclic`. The only `**kwargs` forwarder (`lnaMoves._quiet`) is never handed `allowCyclic`. Repo-wide, `allowCyclic=True` appears only in old workshop scripts (rounds 065, 078, 102, 103), which are not library code. The claim holds.
- I fetched EL 1901.09461 and KOT 1907.10981 (current e-prints, each in its own scratch directory), plus BHL 0906.3422v4 and Ladkani math/0702060v3 to check the E-272 caveat. I recomputed the theorem counters from the LaTeX, skipping commented environments; EL uses one shared counter per section and KOT the same.
  - EL Sec. 5: 1205 = Def. 5.3, 1225 = Prop. 5.5, 1280 = Conj. 5.9, 1284 = Rem. 5.10, 1305 = Conj. 5.12, 1310 = Prop. 5.13. Sec. 6: 1529 = Lemma 6.2, 1562 = Lemma 6.3, 1627 = Prop. 6.7, 1735 = Prop. 6.13 (the commented `predl` at l. 1775 correctly excluded). All match.
  - KOT: 362 = Lemma 2.3, 389 = Def. 2.4, 816 = Lemma 4.1, 844 = Thm 4.2. Line 238 reads "In all known examples, the inequality in the theorem is an equality." All match.
  - Ladkani l. 1125: "k denotes an algebraically closed field". BHL l. 480: "K be an algebraically closed field". Prop. 2.1 begins at l. 515. The caveat is real.

## True?

- (a) H-031 moot for the library: correct. A loop at i puts i on an oriented cycle (E-279). So i ∈ D(i) and D(i) is cyclic, and the guard at l. 323-328 raises. For left steps the guard runs on Q^op, where i is still on a cycle. The submission retires a backlog item; it does not settle H-031. H-031 remains an unresolved statement about dg models, with its proved part in E-319/E-322. The chair's status line should say "RETIRED (moot for library; not decided)", not anything that reads as resolved.
- (b) The slope bracket: correct. Take a nonzero Y with ν^p Y ≅ Y[q]. Then e_-(A, ν^{pk}Y) = lo(Y) − qk, so F-Udim(A, Y) = F-Ldim(A, Y) = q/p. EL Lemma 6.3 (l. 1562: any G_1, G_2 against generators) then gives lSdim ≤ q/p ≤ uSdim. The rate-form equivalence also holds:
  - (⇐) is EL 6.3 applied to X.
  - (⇒) is X = A together with the bracket. This needs s_max and s_min to be attained by actual periodic objects, which is how they are defined at the 7 algebras.
- The KOT route: Lemma 4.1(i) (field-free proof, read) iterates to φ⁺(ν^k X) ≤ φ⁺(X) + k·gldim σ. The heart-to-phase step "−lo(Z) ≤ φ⁺(Z) − a" is right: the nonzero map H^{lo}(Z)[−lo] → Z forces φ⁺(Z) ≥ a − lo. It uses mod A ⊂ P_σ[a, b] with b − a finite, which holds because the heart has finitely many simples. "No hi analogue" is also correct: 4.1(ii) bounds φ⁻ increments from above only. Prop. 4.3's hypothesis makes every phase move by about s, so it forces a single slope; "cannot apply here" holds.
- Caveat to state in the H-033 note: KOT works over C with Stab_Λ (support property). The library's fields are Q and F_p, so target (ii) in Next needs either base change or the field-free proof of 4.1 re-checked in the setting used.
- Trivial: the text says EL 6.3 is at l. 1562 and the table says 1563 (the `\begin` line versus the `\label` line). Def. 5.3 likewise sits at l. 1205 / 1206.

## New?

- `grep -rniE "serre dim|uSdim|lSdim|Elagin|Kikuta|1901.09461|1907.10981|lower Serre"` over `research/` finds only E-393's request; there is no literature file. The bracket [lSdim, uSdim] and the KOT 4.1 route are new to the record.
- The author correctly classes Lemma U and the rate equivalence as the EL 6.2/6.3 mechanism, not new mathematics.
- H-031's non-load-bearing status is already in E-315 ("still moot for library steps (E-279)") and E-360. What is new is the code-line evidence and the retirement itself.
- The E-272 field caveat is new; E-272 and E-308 currently carry the NO verdicts, and the caveat does not change them (base change, E-339).

## Evidenced?

Yes. Every number comes with a version, a line, and how it was matched, and the counter method is stated together with the pitfall it avoided. The *Power* line ("n/a, literature; the refusal test is the control") holds for what it claims. The test shows that the guard fires. The grep, not the test, shows that no call site bypasses it, and the submission gives both. The phase-to-degree step is flagged as the author's own, and it checks out (above).

## Scope

The title matches the content. "The bounded-offset form is in neither paper" is a claim about these two papers only, and is worded that way. The submission says plainly that uSdim = s_max is not claimed at any algebra.

Not re-checked by me: Scherotzke, KLM, LdlP and Lenzing theorem numbers (not cheap, and nothing in this round's claims rests on them). The chair should promote those four files on the author's matching alone, marked as such.

## Required for acceptance

None. Non-blocking notes for the chair:
1. Record H-031 as retired for being moot, with its truth left undecided.
2. The KOT literature file and the H-033 target (ii) should say "over C; field-free proof of 4.1 to be re-checked for Q / F_p".
