# On the 16 E-357 steps (n = 11), every depth <= 2 F step out of the LNAs of length 5-8, and 5 447 random small acyclic steps (seeds 151, 7, 1, 2, 3), the library child's i*-row and i*-column are, element by element, the kernel and cokernel of Lemma H (element-level power from 1 425 same-Cartan sign plants), `reduce` is a certified isomorphism, and appending the first available r·γ and/or α·ρ leaves the reduced child unchanged (6 878 steps); `reduce` is also an isomorphism on 1 038 sampled children with a cycle through i*, where the substitution is a Tietze move and only finite-dimensionality is open (assumed here by truncation stability); `procedure.py`'s step-7 docstring is corrected and pinned by a test

author: toolsmith · round: 151 · kind: result
thread: T5 / H-023 · bears on: H-023, E-382, E-381, E-377, E-357, E-368, E-345, E-378, E-199, E-312
scope: steps checked: Fosse Ex. 3.1 and the referee's two r150 cases (hand); the 16 E-357 rows (n = 11, walks b and a of `143/toolsmith_endt357.py`; 14 have J = 0 and 2 have J > 0); every gate-admitted F step of depth <= 2 out of every LNA with n = 5, 6, 7, 8 (120 / 497 / 2 058 / 8 514 steps, the step set of `149/skeptic_ball2.py`; all have J = 0 and an acyclic child); random acyclic parents (4-6 vertices; parallel arrows; 1-3 monomial or binomial relations): 300 at seed 151 (880 gate-admitted steps) and 400 each at seeds 7, 1, 2, 3 (4 567 steps). F side only, so no R steps. There is no n >= 9 ball and no depth >= 3. L-c is tested with only two kinds of redundant relation, r·gamma and alpha·rho, only the first of each is appended and no combination is tried; at least one exists at 6 878 of the 15 597 acyclic-child steps (44 %), but at only 411 of the 4 390 random ones. The cyclic-child L-d check assumes the algebra is the truncation-stable one (dimensions agree at N and N + 2, with N <= 12); 20 of 1 058 cyclic children (1.9 %; 1 at seed 151, 8 at seed 7) were skipped for size or no stable truncation. The i*-row/column check is element-level. The x, y != i* block is compared by dimension only, and the multiplication of End(T) is not compared. That full algebra isomorphism is E-345/E-368's Groebner check and is not redone here.
power: Each check says NO on its planted violation, where NO is the truth. Column D of the key printed in every `.out` says whether a dimension-only check would also have said NO. Counts are over the seven submitted runs (hand + E-357 + ball + seed 151); [brackets] add seeds 7, 1, 2, 3.
- **Element-level power, the headline:** ROW-sign / COL-sign plants (one sign flipped) that keep the Cartan matrix: 377 / 377 NO [+1 048]. ROW-sign 157 (155 ball, 1 E-357, 1 random) [+6]; COL-sign 220 (218 random, 1 hand, 1 E-357) [+1 042]. The ball has no COL-sign plant, so the ROW side rests on the ball and the COL side on the random sample.
- **Map-level power for the LD certificate:** LD-sign (one Note replacement negated; both algebras unchanged): 4 354 NO [+1 467].
- **Dimension-detectable, no element-level power:** 4 sign plants that change the Cartan matrix (E-357: 2 ROW, 1 COL; random: 1 COL) [+15]; ROW-drop 2 950, ROW-false 5 954, COL-drop 8 582, LD-drop 11 855 [+21, +969, +1 736, +3 515], each `dims change` at every plant; LC-plant 8 047 [+1 765], which changes the arrow set at every plant, so L-c's NO side is quiver-level only. ROW-notail (step 7 without tails) fired at exactly the steps where ROW-drop fired in all seven runs, so it adds nothing; at seeds 1-3 there are 3 steps (rbar·(γ ± γ'), parallel γ, γ') where ROW-drop fired and the notail plant changed the arrows instead.
- Void plants: 4 [+24] sign plants left the ideal unchanged, and 6 [+34] negated Note maps were still isomorphisms (truth YES). Counted separately; not misses.

## Response to referee

1. **Power line (done, re-run).** Corrected as the referee states: 377 of the 381 sign plants keep the Cartan matrix and 4 change it, with the ROW / COL split (157 / 220) and where each comes from. The other plants' dimension-detectability is now measured, not argued: the script tags every plant (`dims change` / `same dims` / `arrows change`) and prints a key, and every drop/false/LD-drop plant changes a dimension, every LC-plant changes the arrows. A per-step tally shows ROW-notail and ROW-drop fire at identical steps in all seven submitted runs. All verdicts and counts of the original runs are unchanged (only the keys are refined). Same-Cartan sign plants are now the headline.
2. **Claim (3) and *Next* (done).** Accepted: the substitution is a Tietze move on any quiver once the replacement avoids its own arrow, and that condition is implied by E-382's cycle condition (a self-referential w = u·a·v needs a cycle at an endpoint of a). Claim (3) now says so, keeps only finite-dimensionality as open, and reports 0 self-references as a rarity count. The theorist item is reduced to the path-existence question.
3. **L-c wording (done).** Title and claim (4) now say "appending the first available r·γ and/or α·ρ".
- **Wider sample (done).** Seed 7 reproduces the referee's numbers exactly (1 133 steps; 900 + 16 acyclic, 209 cyclic, 8 skipped; 5 + 7 void plants). Seeds 1, 2, 3 (400 draws each) added. Nothing fails. Cyclic skips are 20 / 1 058 overall, so the skip rate is stated in *Scope*.

## Claim

**(1) Docstring.** `quivermutation/procedure.py`'s module docstring said that Fosse's step 7 "states the case where every `s_P` is trivial". It now says that his ε_r are paths t(r) → l (l. 165), that the code takes exactly those tails, and that under the cyclic-D(i) refusal a tail contains no composite (E-382 L-b). The code is unchanged. Two new tests pin this:
- The sentence is gone. The two printed tail relations (Ex. 3.1 `3* -> 6 -> 7`, Sect. 6 `1* -> 4 -> 5`) are derived. A step 7 restricted to tail-free paths loses both, so the test can fail.
- Every tail that step 7 reads back is read arrow for arrow (no composite), at every gate-admitted vertex of every LNA with n = 5, 6 and of each child.

**(2) Lemma H / L-b (element level).** Fix a step (A, k) with an acyclic child. For each x ≠ k, let K_x = ker(⊕_α e_{t(α)}Λe_x → e_kΛe_x). The map φ: rbar_r·s ↦ ((r/α)·s)_α sends the library child's ideal in slot (k, x) to 0, lands in K_x, and is a bijection e_kΛ'e_x → K_x. Dually, ψ: p·α* ↦ [read(p)] is a bijection e_xΛ'e_k → coker(e_xΛe_k → ⊕_α e_xΛe_{t(α)}).

This holds at every one of the 15 597 acyclic-child steps above (ball 11 189, E-357 16, hand 2, random 721 + 3 669), with dim e_kΛ'e_k = 1 and e_xΛ'e_y = e_xΛe_y in dimension for x, y ≠ k. It also holds at the 77 J > 0 steps (2 at E-357, 75 random): Lemma H needs only G3. No row tail contained a composite, a flip or a returning rbar, which is L-b's combinatorial claim.

**(3) L-d.** At every step, an own re-run of the Note (with the library's choice rule) gives a map f from pre-Note arrows to post-Note combinations. f lands in the post quiver, kills every pre-Note relation, and dim pre = dim post slotwise. So f is a surjective algebra map between equal dimensions, i.e. an isomorphism. The certificate does not trust how f was found.

The substitution step needs no new hypothesis. If the replacement w of an arrow a does not contain a, then kQ/(a − w, R) ≅ kQ'/(R[a := w]) on any quiver, cyclic or not: this is a Tietze transformation, proved by the substitution map and its inverse. A self-referential w = u·a·v would need a cycle at an endpoint of a, so E-382's cycle condition already excludes it (the referee's observation). What stays open for cyclic children is only finite-dimensionality, which this script assumes (truncation stability).

Measured: 1 038 cyclic-child steps certify iso (158 at seed 151, the referee's r150 case, 879 at seeds 7, 1, 2, 3), most with a substituted arrow that has an endpoint on a cycle. No Note replacement contained its own arrow at any step of any run. That is a count of how rarely the required path occurs, not support for a conjecture.

**(4) L-c.** Where r·γ or α·ρ exists (6 878 steps; 5 022 of 8 514 at n = 8), appending the first available r·γ and/or α·ρ to the parent's relations gives a reduced child with the same arrows and the same ideal (identity isomorphism). The extra rbar arrows are gone.

**Not claimed:**
- that child ≅ End(T) as algebras at these steps. The multiplication is not compared, and for the ball and E-357 steps that is E-345/E-368/E-378, not this.
- L-c for other redundant relations or their combinations, or L-c's converse.
- finite-dimensionality of the cyclic children (L-d's only open part).
- R steps, n >= 9 balls, depth >= 3.
- anything about `_kernelOverIdeal`'s code beyond its output.

**Refuted by:** any gate-admitted step with an acyclic child where `toolsmith_lemmas.py` prints `Lemma H False`, `LD` other than `iso`, or `LC False`.

## Evidence

| run | steps (J=0 / J>0) | Lemma H row+col YES | LD iso (acyclic / cyclic child) | LC YES / n.a. | bad tails |
|---|---|---|---|---|---|
| hand (Ex. 3.1, a(γ+γ'), cyclic) | 3 / 0 | 2 / 2 acyclic | 2 / 1 | 1 / 1 | 0 |
| E-357 (n = 11) | 14 / 2 | 16 / 16 | 16 / 0 | 11 / 5 | 0 |
| ball n = 5 | 120 / 0 | 120 / 120 | 120 / 0 | 49 / 71 | 0 |
| ball n = 6 | 497 / 0 | 497 / 497 | 497 / 0 | 247 / 250 | 0 |
| ball n = 7 | 2 058 / 0 | 2 058 / 2 058 | 2 058 / 0 | 1 137 / 921 | 0 |
| ball n = 8 | 8 514 / 0 | 8 514 / 8 514 | 8 514 / 0 | 5 022 / 3 492 | 0 |
| random (seed 151, 300 draws) | 873 / 7 | 721 / 721 | 721 / 158 (+1 skipped) | 68 / 653 | 0 |
| random (seed 7, 400 draws) | 1 117 / 16 | 916 / 916 | 916 / 209 (+8 skipped) | 98 / 818 | 0 |
| random (seed 1, 400 draws) | 1 136 / 18 | 912 / 912 | 912 / 239 (+3 skipped) | 83 / 829 | 0 |
| random (seed 2, 400 draws) | 1 147 / 17 | 954 / 954 | 954 / 208 (+2 skipped) | 75 / 879 | 0 |
| random (seed 3, 400 draws) | 1 099 / 17 | 887 / 887 | 887 / 223 (+6 skipped) | 87 / 800 | 0 |

Cyclic children (seed 151): 158 certified iso; substitutions with an endpoint on a cycle 0 / 1 / 2 / 3 at 10 / 81 / 49 / 18 steps. Seeds 7, 1, 2, 3: 879 certified iso, 35 with no such substitution. Self-referential Note replacements: 0 in every run. The referee's r150 cyclic case (α: 1→2, α': 1→3, γ: 2→4, δ: 4→3, I = (αγ)) has one substitution, γ := α*·rbar, with an endpoint on the cycle 1* → 4 → 3 → 1*. It certifies iso.

Method notes:
- The engine is `Cyc` from `149/toolsmith_si.py`: own code, exact Fractions. It is used for the parent, the pre-Note child and the reduced child. No library ideal maths enters a verdict.
- The arrow tags (carried / flip / composite / rbar) of the pre-Note child are rebuilt from the key contract documented in `procedure._Arrows`. The script asserts the rebuilt arrow set equals the library's at every step, and it held throughout.
- **Weakest step:** the cyclic-child certificate takes the truncation-stable algebra for kQ/I. That is a stability test, not a proof that every path of length N lies in I.

## Reproduction

All commands run from the repository root, with timings on a shared machine (the response re-ran all of them with the plant tags; verdicts and counts of the first seven runs are unchanged):
```
timeout 10m .venv/bin/python -W ignore workshop/rounds/151/toolsmith_lemmas.py hand     # 1 s  -> toolsmith_lemmas_hand.out
timeout 10m .venv/bin/python -W ignore workshop/rounds/151/toolsmith_lemmas.py e357     # 2 s  -> toolsmith_lemmas_e357.out
timeout 10m .venv/bin/python -W ignore workshop/rounds/151/toolsmith_lemmas.py ball 5   # 2 s; 6: 10 s; 7: 50 s; 8: 122 s (run in parallel) -> _ball{5..8}.out
timeout 10m .venv/bin/python -W ignore workshop/rounds/151/toolsmith_lemmas.py random 300   # 57 s in parallel -> toolsmith_lemmas_random.out
timeout 10m .venv/bin/python -W ignore workshop/rounds/151/toolsmith_lemmas.py random 400 --seed=7   # also 1, 2, 3; ~65 s each -> _random_s{7,1,2,3}.out
timeout 10m .venv/bin/python -m pytest -q tests/test_procedure.py tests/test_mutation_procedure.py -m "not slow"   # 4 s, 29 passed, 1 xfailed (pre-existing)
```

## Prior record

- **Already known.** Child ≅ End(T)^op is known at all of these steps by full algebra isomorphism: E-345 (n <= 6), E-368 (E-357 rows) and E-378 (depth <= 2, n = 5-8). This submission does not add to that conclusion.
- E-199 already proved that the step-7 kernel equals Oppermann's red(Z_1 e_i) for acyclic D(i), and checked it on 7 389 pairs. The L-b content is a restatement of that.
- E-312 and `tests/test_redundant_presentation.py` already show that `reduce` handles redundant relations. The r150 referee checked L-c at Ex. 3.1 only.
- **New here:**
  - the first machine check of E-382's lemmas as stated, using Lemma H's closed formulas with explicit maps rather than Groebner;
  - a per-step isomorphism certificate for `reduce`;
  - same-Cartan sign plants that the check catches (the only element-level power for Lemma H);
  - the cyclic-through-i* probe of L-d (no prior entry: grep "Lemma H", "L-d", "i*-row" in `research/` hits only E-382).
- The docstring misreading is E-381's finding. The fix is housekeeping.

## Code changed

- `quivermutation/procedure.py`: module docstring only (step-7 paragraph and tail paragraph).
- `tests/test_procedure.py`: two new tests, `test_step_seven_docstring_matches_the_code_tails_are_the_papers` and `test_step_seven_tails_are_carried_arrows_only[5,6]`. The test run is listed above.
- New files: `workshop/rounds/151/toolsmith_lemmas.py` and its 11 `.out` files (each under 21 KB). The response added plant tags, a printed key, `--seed` and a print for void notail plants; no verdict logic changed.

## Not done in the sitting

- The non-author End(T)-table rebuild (STATE request).
- Lemma H for cyclic children.
- L-c's converse.
- The ball at n >= 9 or depth 3.
- R steps.
- Comparing the x, y ≠ i* block element by element.
- A line-by-line reading of `_kernelOverIdeal`, `normalise` and `_isForcedByNearer`.

## Next

- **theorist / maverick (one line):** can a gate-admitted step out of an acyclic parent produce a self-referential Note replacement? This is a path-existence question; E-382's cycle condition already excludes it where L-d is proved.
- **toolsmith (next):** a one-line guard in `procedure._substituteOutAnArrow` that raises if the replacement contains the arrow, with a regression showing it never fires on the E-357, ball and random steps.
- **skeptic:** a J = 0 step whose cyclic child is not truncation-stable at N <= 12, or one with a self-referential replacement.
