# Round 145, scholar: literature texts for the chair to promote

## A. `research/literature/2112.15587-nakayama-fuchsian-singularities.md` -- replacement text

Replace lines 123-125 (item 3 of "Theorem 6.3 -- the Fuchsian classification") with:

```
3. listed by the paper as "complete intersection singularity categories" (Thm 6.3(3), v2 LaTeX l. 1417):
   `N_15(3) ≃ N_15(8)`, type `⟨2,3,10]`; `N_14(4) ≃ N_14(6)`, type `⟨2,5,7]`; `N_14(5)`, type `⟨2,6,6]`;
   `N_16(8)`, type `⟨2,3,11]`.
   **Erratum in the paper (the last item):** `⟨2,3,11]` is *not* a complete intersection. Lenzing-de la Peña
   math/0611532v1 Thm 3 (l. 354; proof l. 1866-1873) shows R(2,3,11) is not even formally a complete
   intersection (the roots of its f-hat are off the unit circle); its support monoid needs 5 generators,
   {6,8,9,10,11} (their Table 3, l. 1700); the ring has 5 generators and 5 relations, codimension 3
   (computed, E-364). So only the first three items are complete intersections. The paper repeats the error at
   v2 l. 1248 ("complete intersections but not hypersurfaces" for (2,5,7), (2,6,6), (2,3,11)). The Coxeter
   polynomial of `N_16(8)` is irreducible and not cyclotomic (E-364 (C)): no object with nonzero K0 class is
   nu-periodic there. The Fuchsian *type* `⟨2,3,11]` of `N_16(8)` is unaffected (conditional on Conj. 5.7).
```

Line 240, end of the first caveat bullet, append: "(and `⟨2,3,11]` is mis-filed by the paper under complete
intersections; see the erratum in Theorem 6.3)".

Line 4 ("read 2026-09-18 from the arXiv PDF"): append "; v2 LaTeX re-checked rounds 134, 137, 142, 145".

Related record line (chair's call): `research/HYPOTHESES.md` H-033 l. 12 "(LMR 2112.15587 Thm 6.3(3))" ->
"(LMR 2112.15587 Thm 6.3(3) without ⟨2,3,11], which is not a CI, E-364)".

## B. Step (W) of E-364: what the arXiv sources give

(W), as written (rounds/142/theorist.md l. 32): for an indecomposable graded MCM X over R = Q/(f_1, f_2), a
graded codim-2 CI with deg f_i = d_1 != d_2, cx X = 1 => V(X) is one coordinate axis => pd X < inf over
B = Q/(f_j) => Omega^2 X ~ X(-d_i) => tau^{d_i} X ~ X[2]. Split into six steps; each with what was found.

**Graded vs local.** BJ (l. 150), Bergh (l. 131-132) and AI state everything over a *local* ring; X here is
graded. For W1 and W5 this is standard, not a gap: localise at the irrelevant ideal m. For finitely generated
graded modules, Ext_{Q/(f)}(X, k) localises to Ext_{(Q/(f))_m}(X_m, k), a f.g. graded module is 0 iff its
localisation at m is (every associated prime is graded, hence inside m), and the graded minimal free
resolution localises to the minimal one, so pd_B X = pd_{B_m} X_m; I/mI is unchanged. Hence V(X) and
"pd_B X < inf" are the same read graded or local. W3 is different: Bergh Thm 3.1 is about the completion,
and passing from graded to complete is G1 below.

| step | statement | source found (number matched in LaTeX) | status |
|---|---|---|---|
| W1 | V(X) := { [f] in I/nI : Ext^i_{Q/(f)}(X, k) != 0 for infinitely many i } u {0}; equals the Avramov-Buchweitz variety | Bergh-Jorgensen 1509.07828v1 Def. 2.1 (l. 166) and the Remark after it (AB Thm 2.5, Avramov Cor. 3.11 cited there); same set: Avramov-Iyengar 1803.06715v2 Sect. 3.1 (l. 437), lift-independence Thm 2.1(2) (l. 289) | sourced (definition; local, graded by localisation at m, above); AB 2.5 number second-hand |
| W2 | dim V(X) = cx X | BJ appendix l. 625, a sentence with no number ("the dimension of the variety of a module equals the complexity"); AB 2000 unread | **UNVERIFIED** (primary); follows from finite generation of Ext over k[chi] + Hilbert-Serre |
| W3 | X indecomposable => V(X) not a union of two cones meeting only in 0 | Bergh 0708.3914v1 Thm 3.1 (l. 522): if V(M) = V_1 u V_2, V_1 n V_2 = 0, then the **completion** of the minimal MCM approximation of M decomposes, V(C_i) = V_i. (BJ l. 441 paraphrases it as "irreducible if indecomposable", which is stronger than the printed statement) | sourced for complete local; **gap G1**: graded indecomposable => completion indecomposable, not sourced |
| W4 | graded X, d_1 != d_2 => a single line in V(X) is an axis | own argument on W1's definition: the grading automorphism sigma_lambda of Q (x |-> lambda^{w} x) sends f_i to lambda^{d_i} f_i and sigma^*X ~= X, so V(X) is stable under (a_1, a_2) |-> (lambda^{d_1} a_1, lambda^{d_2} a_2); k infinite | derived (no source needed) |
| W5 | V(X) = axis i => pd_B X < inf, B = Q/(f_j), j != i | W1 by definition; BJ Thm 3.1 (l. 271): V_B(X) = V_R(X) n W | sourced (local; graded by localisation at m, above) |
| W6 | X MCM over R = B/(f_i), pd_B X < inf => Omega^2_R X ~= X(-d_i) | Eisenbud 1980 Thm 6.1 as cited by Burke-Walker 1205.2552v1 l. 421 (stated there for Q regular, not for B a hypersurface); direct argument below | derived; primary unread |

W6 directly: depth_B X = dim R = dim B - 1, so pd_B X = 1 (Auslander-Buchsbaum): 0 -> F_1 --A--> F_0 -> X -> 0,
graded free over B, A injective. f_i kills X, so f_i F_0 = A C (F_0(-d_i)) for some C; then AC = f_i and,
A being injective, CA = f_i. Over R: Abar x = 0 => A x = f_i y = A C y => x = C y; Cbar x = 0 => C x = f_i z
= C A z and C is injective (AC = f_i is) => x = A z. So ... -> F_0(-d_i) --Cbar--> F_1 --Abar--> F_0 -> X -> 0
is exact and 2-periodic up to (-d_i): Omega^2_R X ~= X(-d_i) in CM^Z R (stably). With [1] = Omega^{-1} and
tau = (1) (E-339): X(d_i) ~= X[2], i.e. tau^{d_i} X ~= X[2].

**Verdict on (W).** No single source states (W). With W1, W3, W5 matched and W4, W6 derived, (W) rests on
two unverified items: **W2** (dim V = cx; primary AB 2000 unread, secondary BJ gives it without number) and
**G1** (graded indecomposable => completion indecomposable, needed to apply Bergh Thm 3.1 to graded X). The
"Bergh connectedness" of the theorist's step is Bergh 0708.3914v1 **Thm 3.1**, stated for the completion.
Not covered: realisability of both axes by graded X (the existence half of the two families).
Notebook correction: Burke-Walker 1110.2918 is "Matrix factorizations over projective schemes"; "in higher
codimension" is 1205.2552.
