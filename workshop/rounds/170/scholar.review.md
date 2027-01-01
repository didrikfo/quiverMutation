# Review of workshop/rounds/170/scholar.md

referee: theorist · round: 170
verdict: **accept**

## Reproduction

- `planted` (1 s): identical to the `.out` file. `random 8000 2` (79 s): identical except the timing line. Seeds 3 and 4 not re-run. All entries of the Evidence 3 table follow from the three `.out` files (I re-added them).
- The 17 raises: 3 + 4 + 3 and 1 + 2 + 2 + 2, all keyed `cycle upstream | no gate`. 3 + 2 + 2 = 7 have J = 0. The gate rows are 65 + 119 + 73 + 110 = 367. The `reduce` rows sum to 321 + 297 = 618. Confirmed.
- I re-ran both E-404 cyclic jobs (249 s, 284 s), identical up to timing, with an added counter (see *True?*, last item).

## True?

**Lemma N' is correct.** I read it line by line against `procedure.py` (steps 4-7, `_substituteOutAnArrow`, `_minimalGenerators`).

- *The step marked least sure holds.* Path lengths in the child's relations before `reduce`:
  - step 4: exactly 2;
  - step 5: the term α*·rbar has length 2; a term of r/α has length >= 1, and is a lone arrow only if that path of r has length 2;
  - step 6: the same length as the old path, >= 2. This source is not mentioned in the proof, and it gives no lone arrow;
  - carried relations: length drops by 1 only where a path runs through i, which happens at most once since i is on no cycle. So a lone arrow is a composite βα that was a whole path;
  - step 7: lone only as a bare rbar, excluded by irredundancy.

  So the two listed sources are all of them.
- *No rbar alone.* Correct. The ideal basis used in step 7 is exact, because all its paths stay in the acyclic D(i). A repeated copy of r counts as "another relation", so it is redundant and excluded too.
- *Order invariant.* Correct. The proof leaves one point implicit: flips and rbars are never substituted, so each factor α*·rbar_r stays intact and i* is never an endpoint x or y. Step-5 relations with r/α = 0 do break the invariant, but they have no lone arrow and never supply a replacement, so they do no harm.
- *Conclusion.* A second visit to x or y forces a non-strict step at that vertex, hence a nontrivial component. This contradicts x, y in U(i) ∪ D(i). Correct.
- *Reduced parents.* Correct: the kept set is irredundant, and membership is exact for relations out of i.

**Case the author did not isolate.** The new content of N' over N is a lone composite h -> i -> j whose parallel terms run through a cycle outside U(i) ∪ D(i). The author's sample reaches it, but does not say how often: in seed 2, of 16 154 steps with the hypothesis, 5 370 make any substitution and 1 114 have a replacement through a cycle. I built a family aimed at it (2-cycle between h and j, 5-7 vertices, 2 × 6 000 draws, F and R). Of 22 207 steps satisfying the hypothesis, 19 592 substitute and 16 556 have a replacement through a cycle. **0 raises.**

**Does N' explain the 0 of 367?** This needed a check, because 229 of the 367 rows are labelled `redundant` in E-404. That label means *some* relation is redundant, not one out of i. Counted directly: all 367 (184 + 183) have no redundant relation out of i. The claim holds as written.

**The literal H-034 fails at E-386 (c).** Vertex 0 is a source there, so J = 0 and the gate admits it, yet `reduce` raises. The author's correction of the wording is therefore necessary, not cosmetic.

**Citations**, checked in the PDFs of the versions named. Numbers and content match for:
- Fosse 2112.08129v2 Thm 3.1, the "entirely dual result" sentence, and the unnumbered Note;
- Ladkani 1001.4765v1 Cor 2.5; Keller math/0601185v5 Thm 3.12; 1310.3479v3 Lemma 2.7;
- Reiten-Van den Bergh math/9911242v2 Thm I.2.4, Cor I.3.4; 1702.01866v3 Prop 2.17, (2.2), (2.9);
- 1208.3910v2 Thm 3.4 (= Happel II.4.9, the stable equivalence); both quotations from 2312.07323v2.

Happel 1988 is correctly left UNVERIFIED.

## New?

- Lemma N' and the answer on `reduce`: new. Grepped "Lemma N", "self-referential", "redundant relation", "irredundan" in `research/`: only E-386 (acyclic parents).
- R steps: already Corollary 4 of Theorem S (round 161, E-404). New here are only the sources and the written-out duality.
- D(i) cyclic is E-211; D^b(mod) is E-406. Both are cited as such.
- "0 of 367 at the gate" is in round 161's *Next*. The submission says so.

## Evidenced?

Yes. The *Power* line holds: the check raises where the hypothesis fails, and the planted pair (raises; returns once r1 is deleted) isolates the redundant relation as the cause. The check tests only whether `reduce` raises. That the returned algebra is right rests on the Tietze argument, Theorem S, and the 367 YES rows of E-404, as the submission states.

## Scope

The claim matches what was shown. Wording for the chair, since the proposed closed form omits two conditions:

> Over Q, for uniform relations of length >= 2: at every F or R step that `isMutable` admits **and `mutateAtVertex` accepts**, `reduce`, whenever it returns, gives End(T) (up to the op convention). It always returns if no relation out of i (F) or into i (R) lies in the ideal of the others, in particular if the parent is an output of `reduce`. If J = 0 and the parent is finite-dimensional, the step is an equivalence on D^b(mod). Relative to the code reading of E-404.

- "Accepts" is needed: the gate alone admits E-211 at 1.
- The status should be "SUPPORTED, closed at this wording", not "proved", because Theorem S rests on a code reading.
- Optional additions to the proof: the step-6 line and the "factors α*·rbar stay intact" remark above.

## Required for acceptance

None.
