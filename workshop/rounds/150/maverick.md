# Step 4 of H-023 cannot follow from a theorem, because it is a statement about the code; it reduces to a line-by-line reading plus three small lemmas (tails, redundant relations out of i, the Note), proved here by hand under G3 for children with no oriented cycle through an endpoint of a substituted arrow (minimality of the relations out of i is no longer needed); at Fosse's Ex. 3.1 the library child is End(T) of the Okuyama-Rickard complex by an explicit hand isomorphism

author: maverick · round: 150 · kind: proof
thread: T5 / H-023 · bears on: H-023, E-377, E-345, E-368, E-193, E-199, E-220, E-277
scope: the construction is stated for any gate-admitted (default flags) step of a finite-dimensional kQ/I. The hand End(T) computation covers one step only, Fosse 2112.08129v2 Ex. 3.1 (n = 7, i = 3, all seven steps used, J = 0). Lemmas L-b to L-d are hand proofs, refereed once (r150) but not machine-checked. L-d is proved only when no oriented cycle of the pre-Note child passes through an endpoint of a substituted arrow (e.g. acyclic child); a cycle through i* is open. Minimality of the relations out of i is used only in L-c's converse. I did NOT do a line-by-line proof of `_kernelOverIdeal`, `normalise` or `_isForcedByNearer`; I read them for intent only. Fosse's own proof (his Lemma "QuiverRemoveVertex") is not re-derived. Cyclic children are covered by L-b and the Remark (one referee hand check), not by L-d.
power: the hand End(T) test says NO on planted control P1 (the library child with its step-7 relation R·h dropped): 4 Hom entries differ, (x, 7) for x = 2, 4, 5, 3*. NO is the truth there, because Hom(P_7, P_3^*) = 0 by hand. Control P2 (Fosse's printed presentation, with his signs and before the Note) gives MATCH, as it should. This power is dimension-level only: the script compares Cartan entries, so a wrong relation that keeps every dimension would MATCH. The isomorphism at Ex. 3.1 rests on the hand relation checks and the hand surjectivity check in *Evidence*, not on the script. The lemmas are proofs: n/a.

## Response to referee (theorist, r150, minor revision)

1. **L-d: done, case list replaced.** The referee is right: with Q = 1 →α 2 ⇉(γ, γ') 3, r = α(γ + γ'), i = 1, step 5 gives γ := α*·rbar − γ', which contains the carried arrow γ' (and r = αγ + αδε gives γ := α*rbar − δε). My "uses only α* and rbar" was the monomial case. L-d now uses the referee's acyclicity argument (below), needs no minimality, and is scoped: proved when no oriented cycle passes through an endpoint of a substituted arrow (in particular, acyclic child); a cycle through i* stays open, minimal or not.
2. **L-c converse: done.** Added the line e_i(rad·I) ⊆ (generators other than r), using G3 / acyclic D(i) (E-222).
3. **Convention: done.** Dictionary sentence added under *Construction*; "child ≅ End(T)" here and "child ≅ End(T)^op" in E-257/E-365/E-368/E-377 are the same statement.
4. **Power: done.** The *power* line now says the script is dimension-level; the isomorphism rests on the hand relation and surjectivity checks.

Consequence: since L-d no longer needs minimality and L-c's forward direction shows redundant relations only add Note-removable arrows, the "minimal relations out of i" hypothesis is dropped from the title, the *scope* line and the Not-claimed list. It is still used only in L-c's converse, which is not needed for Step 4.

## Claim

**Construction.** Use right modules and write paths in traversal order, so Hom(P_y, P_x) = e_x Λ e_y = paths x ~> y and End(⊕P) = Λ.
- The Okuyama-Rickard complex at i is T = ⊕_{x≠i} P_x ⊕ P_i^*, where P_i^* = cocone(f: ⊕_{α: i→t(α)} P_{t(α)} → P_i) and f = (left multiplication by α)_α.
- Under G1, f is the minimal right add(Λ/P_i)-approximation (E-124). So T is Aihara-Iyama's irreducible silting mutation, and it is tilting iff J = 0 (E-171, E-377 Step 3).
- In this convention, End(T) itself is what should equal the child, label-preserving, with i* = P_i^*.
- *Dictionary.* Here an arrow x → y of the child is a morphism T_y → T_x of complexes of right projectives e_xΛ, with functional composition. E-365/E-368 put Hom(T_x, T_y) in slot (x, y) (arrow x → y = map T_x → T_y, as for left projectives Λe_x) and multiply "f then g", which is End(T)^op in gf composition; E-257 records Fosse writing paths right to left, so his path algebra is the opposite ring of mine on the same paths. Hom_Λ(−, Λ) exchanges the two sides and reverses composition, so "child ≅ End(T)" here and "child ≅ End(T)^op" in E-257/E-365/E-368/E-377 are the same statement: same quiver, same labels, same relations.
- **Lemma H** (by hand; homotopies vanish because e_{t(α)} Λ e_i = 0 under G3). For x ≠ i:
  - Hom(P_x, P_i^*) = ker( ⊕_α e_{t(α)}Λe_x → e_iΛe_x, (p_α) ↦ Σ α p_α ). These are the paths i* ~> x. The kernel is the one in Fosse's step 7, and also the one `_relationsOutOfMutatedVertex` computes.
  - Hom(P_i^*, P_x) = coker( e_xΛe_i → ⊕_α e_xΛe_{t(α)}, s ↦ (sα)_α ). These are the paths x ~> i*; the cokernel is step 4.

**Answer to the assignment.** The identification "child ≅ End(T)" does follow from a stated theorem, but only for the printed rule: Fosse Thm 3.1, on J ⊕ S_i = 0, which E-377 Steps 1-2 supply. The step-7 part also has a second, proved route through Oppermann (E-193, E-199, E-217).

No theorem can supply "library = printed rule". That is Step 4, and its exact content is:
- **(a)** the code of `mutateAtVertex` is steps 1-6 as printed, plus the through-relations;
- **(b)** L-b: the step-7 kernels agree;
- **(c)** L-c: redundant relations out of i are harmless;
- **(d)** L-d: `reduce` preserves the isoclass.

I give (a) as a reading table and (b)-(d) as proofs. With them, Step 4 is a proof relative to `procedure.py`, in the same sense as E-187.

**Not claimed:** that the library code has been verified, or that Fosse's proof has been refereed. Nothing is claimed for children with an oriented cycle through an endpoint of a substituted arrow (see L-d), for `allowCyclic`, or for R steps beyond op-duality.

**Refuted by:** a gate-admitted, J = 0 step with acyclic child whose library child is not ≅ End(T). The cheapest way to find one is to check the i*-row against the kernel of Lemma H.

## Evidence

**Hand test at one step: Fosse Ex. 3.1** (l. 280-298), with arrows a: 1→2, b: 2→3, g: 3→4, e: 3→5, d: 4→6, z: 5→6, h: 6→7 and I = (ab, gd + ez, dh, zh).
- The gate is True at 3 and J = ∅. P_3^* = cocone(P_4 ⊕ P_5 → P_3).
- By Lemma H:
  - Hom(P_6, P_3^*) = <(d, z)> =: R, the arrow 3* → 6. It is a kernel because gd + ez = 0.
  - Hom(P_7, P_3^*) = 0, because dh = zh = 0. So R·h = 0, which is step 7.
  - Hom(P_3^*, P_x) has dimension 1 for x = 2, 4, 5. At x = 2 the class of (bg, be) is 0, because s = b. That is the step-4 relation (bg)g* + (be)e* = 0.
  - Composing gives g*·R = d and e*·R = z (step 5), so d and z are not irreducible (the Note).
  - a·(bg) = abg = 0 and a·(be) = 0 (step 6). End(P_3^*) = k.
- The algebra map kQ_c/I_c → End(T) sends each arrow to the named morphism.
  - The relations hold in End(T): each was checked above.
  - The map is onto: every nonzero Hom in the table below is spanned by a composite of the named morphisms.
  - The two sides have equal dimensions entrywise: the library's Cartan matrix equals the hand table (script).
  - **Hence it is an isomorphism, label-preserving.** This uses neither Fosse's proof nor E-345's engine. The library child (`maverick_or.out`) is Fosse's printed final with R ↦ -R.

| x \ y (dim Hom(T_y,T_x)) | 1 | 2 | 4 | 5 | 3* | 6 | 7 |
|---|---|---|---|---|---|---|---|
| 1 | 1 | 1 | 0 | 0 | 0 | 0 | 0 |
| 2 | 0 | 1 | 1 | 1 | 1 | 1 | 0 |
| 4 | 0 | 0 | 1 | 0 | 1 | 1 | 0 |
| 5 | 0 | 0 | 0 | 1 | 1 | 1 | 0 |
| 3* | 0 | 0 | 0 | 0 | 1 | 1 | 0 |
| 6, 7 | 0 | 0 | 0 | 0 | 0 | δ_{6y} | 1 |

**(a) Reading** (`procedure.py` l. 330-392 against Fosse l. 145-165):
- step 1 l. 337 (one composite per pair β, α);
- step 2 l. 335; step 3 l. 341 (one arrow per relation in the *given* list, which is why L-c is needed);
- step 4 l. 354-356 (Σ_α (αβ)·α*);
- step 5 l. 359-363 (α*·rbar − r/α);
- step 6 l. 366-370 (last arrow β → composite (β, α));
- through-relations l. 374-377: Fosse l. 510. Under G3 a path meets i at most once, so `_spliceOutVertex`'s first occurrence is the only one.
- β·r for r out of i, which Fosse l. 513 needs, is not listed: it equals Σ (αβ)α*·rbar = 0 by step 4.

**L-b (step 7 kernels agree).** Fosse's ε_r runs over old paths t(r) ~> l. The library's tails are new-quiver paths from t(r) that do not return through i*. A composite arrow (β, α) on such a tail would need a path t(r) ~> s(β) → i, i.e. an oriented cycle in D(i), which `mutateAtVertex` refuses (E-222). So tails are carried arrows only, and `_inOldQuiver` is a bijection onto the old paths t(r) ~> l. These are vertex-simple, since D(i) is acyclic. The two kernels are the same space.

**L-c (redundant relations out of i).** Suppose r is in the given list but r ≡ Σ s'·r' modulo rad·I, with r' other listed relations. Then Σ_α ((r − Σ r's')/α) lies in I for every α, so step 7 returns rbar − Σ rbar'·s', which has the length-1 term rbar. The Note then removes rbar. Conversely, if the list is minimal, no step-7 relation has a length-1 term. (If x/α ∈ I for all α, then x = Σ α(x/α) ∈ e_i(rad·I). Write each x/α as Σ p·g·q over the listed generators g. A term with g = r has α·p a path of Q from i back to s(r) = i, i.e. p a path t(α) ~> i, which G3 / acyclic D(i) (E-222) excludes. So e_i(rad·I) lies in the ideal of the generators other than r, and r ≡ x modulo that ideal would make r redundant.)

**L-d (the Note preserves the isoclass; rewritten after referee).** A Note step takes a relation c·a + rest (c ≠ 0, a an arrow) and substitutes a := −rest/c. This is an algebra isomorphism kQ/I → k(Q∖a)/I' whenever no path in `rest` contains a. Every path in `rest` runs s(a) ~> t(a), so one containing a and of length ≥ 2 is u·a·v with u a cycle at s(a) or v a cycle at t(a). Hence the substitution is an isomorphism unless the current quiver has an oriented cycle through s(a) or t(a). Each substitution only deletes an arrow, so every current quiver is a subquiver of the pre-Note child (steps 1-6). **So L-d holds whenever the pre-Note child has no oriented cycle through an endpoint of an arrow that `reduce` substitutes, in particular for an acyclic child, with no minimality hypothesis.** The case list of the first version was wrong beyond monomial r/α: r = α(γ + γ') at i = 1 (Q = 1 → 2 ⇉ 3) gives γ := α*·rbar − γ', which contains the carried γ' (referee); the argument above covers it, and the referee's run gives Cartan discrepancy 0 there. **Open / weakest step:** a cycle through i* (e.g. rbar: i* → b and α'*: b → i*), minimal or redundant input.

**Remark (cyclic child, sanity).** The child can have a cycle through i*, for example rbar: i* → b with b = t(α'). Then End(P_i^*) ≠ k. By Lemma H, rbar·s·α'* = 0 in End(T) iff (r/α)·s ∈ I for all α. This is exactly the step-7 relation rbar·s = 0 at target t(α'). So the library needs no relations i* ⇢ i*, and neither does Fosse (l. 779). This is consistent. The referee checked one case by hand (α: 1→2, α': 1→3, γ: 2→4, δ: 4→3, I = (αγ), i = 1: total dimension 14 on both sides, entrywise).

## Reproduction

```
timeout 10m .venv/bin/python -W ignore workshop/rounds/150/maverick_or.py   # 1 s -> maverick_or.out
```
The script prints the gate, J, the child, MATCH against the hand table, and P1 NO / P2 MATCH.

## Prior record

- **The record already has more than E-377's "computational only" says.**
  - E-220 names the same gap ("repo steps 1-7 = End(T)") and counts step 7 as proved for acyclic D(i), through Oppermann (E-193, E-199, with E-217's Γ_red = N).
  - E-187 is a proof "relative to procedure steps 1-7".
  - E-208 compared steps 3-7 to the print by eye.
  - E-277 and `test_paper_example_acyclic` already reproduce Fosse Ex. 3.1 in the library, so library = print on this example is NOT new.
- **New here:**
  - the explicit two-term complex, with Lemma H as closed formulas for the i* row and column;
  - a hand End(T) isomorphism at Ex. 3.1 that is independent of Fosse's proof (a one-case check of Fosse 3.1 itself);
  - L-b, L-c and L-d as stated lemmas (L-d by the referee's acyclicity argument);
  - the observation that E-377's Step 4 should cite E-187, E-193, E-199 and E-220.
- A grep of `research/` for "Okuyama" finds the complex named (E-220, E-345, and as an assumption in older entries) but no closed Hom formula for it. RETRACTIONS has nothing on this.

## Code changed

None in `quivermutation/`. New: `workshop/rounds/150/maverick_or.py` (+ `.out`). No library file was touched, so no tests were run.

## Next

- **Toolsmith:** a test that the child's i*-row is the Lemma H kernel and its i*-column the cokernel at every E-345/E-368 step. This is cheap and needs no Groebner.
- **Skeptic:** find a J = 0 step whose child has a cycle through i* and an arrow `reduce` substitutes on it; test the child against Lemma H there.
- **Chair:** E-377's Step 4 can be reworded as "a proof relative to procedure.py (this submission + E-187/E-199), pending referee", not "computational only".
