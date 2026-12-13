# Review of workshop/rounds/153/theorist.md

referee: skeptic · round: 153
verdict: minor revision

## Reproduction

All five reproduction commands re-run, plus `--minimal` at seed 3. Each took under 2 min: hand 3 s, case 3 s, s1 66 s, min_s1 69 s, min_s3 77 s, s153 113 s. After removing the timing lines, the output matches the committed `.out` files exactly. The table totals check against the `.out` files:
- 1 507 cyclic-through-i* children = 1 + 125 + 460 + 921.
- 735 exact BOUND runs = 1 + 63 + 199 + 472.
- DROP5 says NO on 717 of 735.
- 2 self-references, both in the non-minimal runs (s1 draw 290 and one in s2). The minimal runs have 0.

I also checked things the author did not run:
- **HEAD `reduce` on case (c)** (HEAD `procedure.py` loaded from `git show`): still running after a 30 s alarm. So the hang is real.
- **Tests**: `pytest -q tests/test_procedure.py -m "not slow"` gives 22 passed. The whole non-slow suite gives 1 451 passed, 1 xfailed (199 s).
- **Guard in the library walk** (scratch `ballprobe.py`): I walked F balls with the guarded library (`quiverMutationAtVertex` + `reducePathAlgebra`) and expanded cyclic children too, as `mutationSearchDepthFirst` does. Runs: every LNA at n = 6 to depth 7 (37 731 steps), n = 7 to depth 3 (6 195), n = 8 to depth 4 (79 046). Result: 0 cyclic children, 0 `SelfReferentialNoteError`, 0 hangs. On LNA balls the guard is never reached.

## True?

**Lemma B: holds.** I checked it line by line.
- Arrows into i* are flips and arrows out of i* are rbars (code: `_Arrows` declarations).
- Every interior visit is a factor alpha*·rbar_r. Step 5 rewrites it as r/alpha: carried paths of length >= 1 that avoid i, since Q is acyclic. If r/alpha = 0, the path is 0.
- The weight does not drop. The rewrite removes one interior visit and adds none.
- A path with no interior visit reads back as rbar · s · flip, where s has a Q-reading of length >= |s|. So its weight is <= lam + 1.
- Length bound: #flips <= #rbars + 1 gives w >= (len - 1)/2, so len >= 2 lam + 4 forces w >= lam + 2.
- I found no gap and no counterexample. DROP5 confirms that the check behind it has power.

**Lemma N: holds**, with two points the text leaves implicit. Neither changes the result.
- (i) The kernel condition, times alpha and summed over alpha, gives sum eps_P r_P s_P in sum_alpha alpha·I ⊆ (relations with source != i). For rbar_r the tail is forced to be trivial, because Q' \ i* is acyclic and the target is t(r). The other trivial-tail candidates rbar_{r'} (r' != r, same target) sit on the "others" side. So r lies in the ideal of the others. This is correct. Say the r' case explicitly.
- (ii)/(iii) Only carried, step-5 and step-6 relations can ever hold a one-arrow term of Q' \ i*. Step-4 paths end in a flip, step-7 paths start with an rbar, and no path gets shorter, because replacements have no trivial paths. The non-i* vertices of their paths increase strictly in tau, and splicing keeps that. A self-referential replacement path would have to revisit s(a) or t(a). So the argument is sound.
- (iv) This is right because `postCompose`/`preCompose` keep every term. The spans are genuine ideal elements. I also checked that `_minimalGenerators` output is minimal in the lemma's sense: a kept r_k was tested against a superset of the final others.
- No counterexample: 0 self-references on 921 children of minimal parents, reproduced.

**Claim (c): holds.**
- r1 = 3·r4·f − r2, so r1 is redundant.
- The guarded `reduce` raises; HEAD's `reduce` does not return.
- After `reduce(parent)` (3 relations), the step reduces cleanly.

**Library guard: a narrow regression on valid inputs, and the text misdescribes the old behaviour.** "Before this, `substituteArrow` looped forever, or dropped the relation silently" suggests the drop was always wrong. It was not. Take Q: a: 1→2, x: 2→3, y: 3→2 with I = (a − a x y, x y x). Then a = a(xy)^2 ∈ I, so A = kQ/(a, xyx). HEAD's `reduce` returns exactly that (arrows x, y; relation xyx). The guarded `reduce` raises `SelfReferentialNoteError`. Scratch script `guard.py` reproduces this in 1 s.

The drop is right whenever a·w^N ∈ I. It is wrong in other cases, for example a = aba with no other relation: there ab is idempotent, and the drop gives dim 3 instead of 7. So raising is a defensible conservative choice. But it is a behaviour change on cyclic inputs, not only a fix of a hang. The docstring ("instead of returning a result that may not be isomorphic") is accurate. The submission's sentence is not.

## New?

The proofs are new. "Self-referential", "Tietze", "nilpot" and "weight" turn up no prior proof in `research/`, and nothing in RETRACTIONS.
- E-382 left L-d open for a cycle through an endpoint of a substituted arrow.
- E-384 sampled 1 038 cyclic children and assumed finite-dimensionality from truncation stability.
- **E-384's Scope also says: "E-382's cycle condition already implies a replacement does not contain its own arrow, so only finite-dimensionality is open for cyclic children".** Claim (c) refutes that sentence as written: it is a cyclic child with a self-referential replacement. The sentence is true only with the minimality hypothesis of Lemma N. The Prior record should say so; it currently says only that E-384's generator "never produced" the mechanism.

## Evidenced?

Yes, for the proofs. The machine check is stated by seed, size and count, and it reproduces.

Two wording problems in *Power* (3):
- It says "15 s alarm". The script uses 20 s.
- It says the NO is "true, because the old `reduce` hangs there" for 2 of 460. A hang was shown only for one of them: seed 1 draw 290, which is case (c). The seed-2 instance was run only with the guard, which raised. Either show that HEAD hangs on the seed-2 instance, or say "1 shown to hang; the other is self-referential by the detector".

## Scope

- The title and Claim are correctly limited to acyclic parents.
- Two sentences reach further than the evidence:
  - (b) "settles L-d's open case (E-382) for the search's parents".
  - Code changed: "the error is unreachable from minimal acyclic parents, so the search is unaffected".
- The search expands cyclic children as parents. Lemma N does not cover those, and `_minimalGenerators` is not exact on cyclic quivers. My ball probe (above) found no cyclic children in LNA balls, so the claim holds there empirically.
- Narrowed wording: "for minimal acyclic parents (which include every LNA-ball parent: no cyclic child occurs in the F balls n = 6 to depth 7, n = 7 to depth 3, n = 8 to depth 4)".

## Required for acceptance

1. Replace "dropped the relation silently" in *Code changed* with an accurate account. The drop was correct when a·w^N ∈ I (the a, x, y example above) and wrong otherwise. The guard now raises in both cases on cyclic inputs. Add a sentence on this to the `SelfReferentialNoteError` docstring, or a test pinning the raise on the a, x, y example.
2. Fix *Power* (3): 20 s, not 15 s, and state which of the 2 self-referential cases was shown to hang with HEAD's `reduce` (or run HEAD's `reduce` on the seed-2 one under a 30 s alarm).
3. Narrow the two "search's parents" / "search is unaffected" sentences as in Scope. Add to Prior record that E-384's Scope sentence on cyclic children is false without minimality, with case (c) as the witness, so the chair can annotate E-384.
4. (Optional, presentation) In (b)(i), state the case of a second trivial-tail candidate rbar_{r'} with the same target.
