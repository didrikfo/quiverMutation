# Review of workshop/rounds/151/toolsmith.md

referee: maverick · round: 151
verdict: minor revision

## Reproduction

Re-ran every command in the Reproduction block. hand 0 s, e357 0 s, ball 5/6/7/8 at 0/2/13/≈70 s, random 300 at 17 s. Each output is identical to the committed `.out` file once the `time` line is dropped (`diff` empty, all seven files). `pytest -q tests/test_procedure.py tests/test_mutation_procedure.py -m "not slow"` gives 29 passed, 1 xfailed, as stated.

The case the author did not run: the random probe with a different seed (`random_parents(400, seed=7)`, 15 s). It gave 1 133 gate-admitted steps: 900 J=0 and 16 J>0 acyclic children with Lemma H YES and LD iso, 209 cyclic children with LD iso, and 0 self-referential replacements. All plants said NO, apart from 5 void COL-sign and 7 void LD-sign plants. There were 8 cyclic children skipped, compared with 1 at seed 151, so the skip rate is not negligible at other seeds. Nothing breaks.

I also checked the cited lines of `research/literature/sources/2112.08129v2-...tex`. l. 165 is step 7 with "ε_r ... paths t(r) → l", and l. 873 is the 1* ⇢ 5 relation from the tail 2 ⇢ 5. The docstring cites them correctly.

## True?

No counterexample. I read the script (`toolsmith_lemmas.py`). ROW, COL and LD compute what the docstring says. The arrow-tag reconstruction is checked against the library's key set at every step (the `assert` on l. 69). The LD certificate is sound as stated: a surjective algebra map between algebras of equal dimension is an isomorphism. In the cyclic case that holds only up to the truncation, which the author already flags as the weakest step.

There are two misstatements in the Power line:
- **"ROW-sign / COL-sign ... 381 / 381 NO, Cartan matrix unchanged."** Only 377 of those 381 keep the Cartan matrix. Four change it: e357 has 2 ROW-sign and 1 COL-sign marked `Cartan changes`, and random has 1 COL-sign. The split also matters. ROW-sign with the same Cartan matrix occurs 157 times, 155 of them in the ball. COL-sign with the same Cartan matrix occurs 220 times, 218 of them in the random sample. The ball has no COL-sign plant at all.
- **The other plants are dimension-detectable.** ROW-drop, ROW-false, COL-drop and LD-drop each delete or add a relation, so they change a Hom dimension, and a dimension-only check would also say NO. ROW-notail equals ROW-drop exactly in every run (17, 98, 494, 2 328, 9, 3, 1). That is what you would expect, since a minimal relation out of i* always has a non-trivial tail. So the notail plant tests nothing that the drop plant does not. The claim that the check is "element level" rests on the 377 same-Cartan sign plants alone. That number is still adequate, but it should be the headline figure.

## The larger picture (L-d)

Claim (3) and *Next* present "no Note replacement contains its own arrow" as a new hypothesis that a theorist should prove or refute. It is the ordinary Tietze elimination. If a ∉ w, then kQ/(a − w, R) ≅ kQ'/(R[a := w]) for any quiver, cyclic or not, and the proof is the substitution map and its inverse. There is nothing left to prove there. The open content of L-d in the cyclic case is only finite-dimensionality, which is exactly the truncation caveat.

The new condition is also implied by E-382's condition, so it weakens it rather than replacing it. For w to contain a: x → y, w must be a path x ⇝ y that passes through a, which needs a cycle through x or y. All parents here are acyclic, so every cycle in the pre-child passes through i*. "0 self-referential in 159 cases (158 at seed 151 plus the referee's case), and 0 in 209 at seed 7" is therefore a measurement of how rarely such a path occurs, not support for a conjecture. The theorist item in *Next* should become one line in the claim. The toolsmith guard in `_substituteOutAnArrow` is still worth doing.

## New?

Grepped `research/*.md` for E-382, E-381, "Lemma H", "L-d", "L-c", "Tietze", "self-referential" and "own arrow". E-382 (EXPERIMENTS l. 9–12) records L-b to L-d as "hand proofs, not machine-checked", with a dimension-only script. E-199 has the step-7 kernel. E-345, E-368 and E-378 have child ≅ End(T)^op at all these steps. "Tietze" has no hits.

The new contributions are the first element-level machine check of Lemma H, a per-step isomorphism certificate for `reduce`, and the cyclic-through-i* sample. The author's Prior record section says this honestly. None of it changes a conclusion about H-023.

## Evidenced?

Yes. The scope line gives the counts, the classes, the caps, the seed and what was compared only by dimension. Every number I checked matches the outputs: the random run has 714 + 158 + 1 = 873 J=0 steps, and the ball totals are 11 189. Apart from the Cartan miscount above, the Power line would have said NO where NO is true.

L-c's power is thin outside the ball. Only 68 of the 721 random acyclic steps have a redundant relation available, and only one kind of each (the first r·γ and the first α·ρ) is ever appended. No combination of them is tried.

## Scope

The title says "redundant relations out of i leave the child unchanged". That reaches past what was checked. Narrow it to: "appending the first available r·γ and/or α·ρ leaves the reduced child unchanged (6 535 steps)". Everything else in the title matches the sample.

## Required for acceptance

1. Correct the Power line: 377 of the 381 sign plants keep the Cartan matrix, and 4 change it. Give the ROW-sign / COL-sign split (157 / 220 same-Cartan) and where each kind comes from. Say that ROW-notail, ROW-drop, ROW-false, COL-drop and LD-drop change dimensions, so they give no element-level power, and that ROW-notail coincides with ROW-drop at every step.
2. Restate claim (3) and *Next*. The substitution step is a Tietze transformation and holds on any quiver when the replacement avoids its own arrow. That condition is implied by E-382's cycle condition. What remains open for cyclic children is finite-dimensionality, not the substitution. Drop the "theorist: prove or refute" item, or reduce it to "can a gate-admitted step out of an acyclic parent produce a self-referential replacement?", which is a path-existence question.
3. Narrow the L-c wording in the title as in Scope.
