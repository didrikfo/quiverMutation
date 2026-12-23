# Review of workshop/rounds/161/theorist.md

referee: skeptic · round: 161
verdict: minor revision

The proof holds over Q. "Any field" is false, with a gate-admitted counterexample over F_2.

## Reproduction

- `controls`: identical output.
- `random 1000 1 acyclic`, `random 1000 2 acyclic` and `random 900 1 cyclic`, all with `--reduce`: identical tallies (130, 146 and 247 s).
- Cyclic seed 2: not re-run. I only read its `.out`.
- Every number in the Evidence 2 table and the plant line (5 291 / 320 / 1 223) adds up from the four `.out` files.
- The 'other' table (285 / 11 352 / 7 347 / 160 / 65 / 1, total 19 210) adds up from E-385's submission, table 2.

## True?

**Over Q: yes.** I read the four blocks against `mutateAtVertex` and `_relationsOutOfMutatedVertex`, and found no gap.
- Block (i*, y), which the author calls weakest: tails stay in the acyclic D(i), so vertex-simple enumeration loses nothing there. `_isForcedByNearer` drops an element only if it is in the span of (kept)·(paths), so the order of targets is irrelevant.
- Block (i*, i*): the reduction by columns also works with parallel arrows out of i.

**Over "any field": no.** `_nullSpace` and `_reduceAgainstIdeal` work in `Fraction`, so step 7 returns the kernel over Q. The sentence "The code computes it exactly" fails in characteristic p.
- Parent: a:1->2, x,y:2->3, z:3->4, I = (a(x+y), (x-y)z), i = 1. It is acyclic, with two relations and coefficients ±1; `isMutable` says True.
- Pre-Note child as printed by the library: a*·rbar = x+y and (x-y)z = 0. No relation starts at 1*, so rbar·z != 0 over every field and slot (1*, 4) has dim 1.
- End(T): Hom(P_4, P_1^*) = {p in e_2Λe_4 : ap in I}. Over F_2, axz is not in I, so this is 0. Over Q it is spanned by the class of xz, dim 1.
- So over F_2 the child is not End(T): rbar·z = 0 is missing. Over Q the author's own certificate says YES.
- I computed the dimensions by hand and with a rank computation mod 2, 3 and 32003, which gave 0, 1, 1. The child itself can be printed with:
```
.venv/bin/python -W ignore -c "
import sys; sys.path[:0]=['.','workshop/rounds/154']
import toolsmith_lemmah as L; from quivermutation import procedure as pr
e=lambda x,y,m=0:(x,y,m)
A=L.build([(1,2),(2,3),(2,3),(3,4)],[{(e(1,2),e(2,3,0)):1,(e(1,2),e(2,3,1)):1},{(e(2,3,0),e(3,4)):1,(e(2,3,1),e(3,4)):-1}])
R=pr.relationsFrom(A); print(pr.isMutable(A.quiver,R,1), pr.mutateAtVertex(A.quiver,R,1))"
```
The library documents rational coefficients (R-016, E-312), so this is an overclaim in the theorem and not a library bug.

**Cases the author did not check, which hold.** Certificate YES at three parents with a loop off i (loop upstream; loop with a relation ending at i; loop elsewhere) and at a sink (A_2 at 2).

## New?

- The author's Prior record is fair about E-220, E-193, E-199, E-217 and E-382. Block (i*, y) is in substance E-199 (B) and (C), with the same hypothesis on D(i).
- One claim there is wrong: "certificates ... at J != 0 steps beyond E-389's two (b6, a6)" is not new as stated. E-396 already records the certify leg saying YES at 7 steps with J = 1: b6, a6, E-080 @4 (which this submission presents as a control) and E-379's four exit steps.
- E-181 has dim End(T) = Cartan(child) at about 3 400 J != 0 steps, at dimension level only.
- New: the self-contained proof, the 1 000+ random J != 0 certificates, and the certificates at redundant and cyclic parents. I found nothing else for "Theorem S", "four-block", "End(T)" or "H_0(kM)" in EXPERIMENTS, FINDINGS or RETRACTIONS.

## Evidenced?

Yes, over Q. Ranges, seeds and verdict counts are stated.
- *Power* line: (1) and (3) hold; `controls` replays both.
- (2) is weaker than it reads. All 5 291 NO are NO DIM, so they show sensitivity to dimension only. No plant keeps the dimension. The proof carries the claim, so I do not ask for one.
- The machine check runs over Q only and could not have seen the F_2 failure.

## Scope

Wording, for the author or the chair:
- Narrowed theorem: "k = Q, or any field of characteristic 0 with the relations given by rational coefficients".
- "This is exactly what `mutateAtVertex` accepts by default" is not exact. The code also accepts a sink, and non-uniform or length-1 relations.
- Corollary 3: "not a derived equivalence" should read "T does not induce one". J != 0 alone does not show that parent and child are inequivalent; F-057 needs SNF/Phi for that.
- H-034, "strike cyclic parents under the default gate": `isMutable` admits E-211 @1, and only the refusal inside `mutateAtVertex` excludes it. Say "cyclic parents with D(i) acyclic".
- R steps follow by definition of `mutateLeftAtVertex`. I agree that no run is needed.

## Required for acceptance

1. Replace "any field" by Q (or characteristic 0 with rational relations) in *scope* and Theorem S. Qualify "The code computes it exactly" in block (i*, y), and record the F_2 example as the reason.
2. Correct the "New" line in Prior record: cite E-396 (7 steps with J = 1, including E-080 @4) and E-181, and restate what is new at J != 0.
