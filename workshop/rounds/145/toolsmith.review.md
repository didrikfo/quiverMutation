# Review of workshop/rounds/145/toolsmith.md

referee: skeptic · round: 145
verdict: minor revision

## Reproduction

All three commands re-run, timed out at 10 min. Results:
- `all 90` took 4.6 s. The output matches `toolsmith_ownendt.out` except for two `t` fields (0.1 against 0.2).
- `lna 3060000 90` and `lna 40404000 90` match their `.out` files byte for byte.
- The guard control line prints. `J=0 steps not ISO: []`.
- The tallies match the tables: KILL 41 NO, SWAP 16 NO, PDROP 92 NO and 2 ISO, PERR 16 NO.

Source check:
- `Own` (round 139) reads only `procedure.relationsFrom`, which is the presentation.
- `iso` reads only `ch.arrowRels`, `alg_cartan` and sympy.
- None of the four guarded `ap` names is reachable on the build or iso path, and the guard would raise if one were.
- The claim "no `ap.idealBasis` in the End(T) build or iso" holds.

## True?

The headline holds. The own-engine End(T) is ISO to the library child on 14 of 14 J = 0 steps and on 12 of 12 LNA steps, and child^op is NO on all of them.

The gap is in what the parent-side power shows. Every PDROP and PERR plant changes a Hom dimension. `iso` compares Cartan matrices as its first step, so these plants exercise only the Cartan check, never the multiplication table. The author says so in *Next*. I ran the untested case.

`skeptic_coef.py` (3 s, `skeptic_coef.out`) plants a COEF error that keeps every dimension:
- In one slot (x, y) of `OwnCat`, one spanning vector of e_x I e_y with at least 2 terms gets one coefficient doubled. The rank is unchanged and the span is different.
- That gives 44 plants on the 12 steps whose parents have binomial relations. The other 4 steps, b1, b10 and a1, are monomial.

Results on the 44 plants:

| result | count |
|---|---|
| NO:assert | 5 |
| NO:groebner | 9 (all with non-associative tables) |
| ISO, table not associative | **18** |
| ISO, table associative but changed | 4 (probably truth-ISO by rescaling; not proved) |
| ISO, table identical to the unplanted one (a no-op plant) | 8 |

Those 18 tables are not algebras at all, yet `iso` certifies them ISO. It evaluates the child's relations left to right in `E.M` and never checks that `E.M` is associative.

So an engine bug that leaves every dimension unchanged and breaks multiplication in one slot would not have been caught. The control does not overturn the result: the 16 unplanted own End(T) tables are associative, 16 of 16, with 0 failing triples. A surjective unital homomorphism from kQ/I onto an associative table of equal dimension is an isomorphism, so the 14 ISO verdicts stand. What is missing is the check, not the result.

The truth-ISO argument for the slot-(i, k) PDROP and PERR plants is correct as sketched. Hom(P_i, Y) sees e_i A e_k only through its image under f, and the other three Hom types do not use it. One COEF plant agrees: b6, slot (5, 7) with k = 7, gives an associative table and ISO.

## New?

Yes, narrowly. E-365 records the caveat "End(T) is built from the library's parent ideal basis (`ap.idealBasis`), cross-checked at dimension level only", and this submission removes its first half.
- Nothing in `research/` builds End(T) without `ap.idealBasis`. I grepped EXPERIMENTS, FINDINGS, HYPOTHESES and RETRACTIONS for `E-365`, `E-357`, `own engine`, `own ideal` and `Own`.
- Nothing in `research/` tests the End(T) table for associativity. I grepped `associativ` across `research/`; the only hits are bibliography titles.
- The LNA rows are a code check of Fosse Thm 3.1 (E-360), as the author says.

## Evidenced?

The method is stated precisely: which functions are guarded, which engine is used, which step and which slot. The tables are specific enough to believe without a re-run.

The *Power* line is accurate as written but reads stronger than it is. "16 of 16 planted engine bugs NO" are all dimension-changing (`dimchg=True` on every row). They test the Cartan comparison, not the engine's multiplication. The second half of E-365's caveat, "dimension level only", therefore still applies to the power against parent-side errors. It is not removed.

## Scope

The title and claim match what was checked: 14 plus 12 J = 0 steps, F side, acyclic. Narrow one sentence. "the verdict no longer depends on" the library ideal maths should be qualified: "its parent-side error detection is at Cartan level (PDROP, PERR); a dimension-preserving engine error was detected only after the associativity check was added".

## Required for acceptance

1. Add an associativity check of the End(T) table (`E.M`) to `one_step` and print it per row.
   - It must be 0 failing triples on all 16 + 12 rows. My `assoc()` in `skeptic_coef.py` does this and takes seconds.
   - Report that it turns the 18 ISO-but-non-associative COEF plants into NO. You can import or copy `skeptic_coef.py`.
2. Restate the *Power* line:
   - PDROP and PERR are Cartan-level catches.
   - Give the COEF result after item 1: 27 non-associative plants NO, 5 NO:assert, 8 no-op, 4 associative changed ISO.
   - Say whether those 4 are truth-ISO, with a rescaling given or "not proved".
3. Change the sentence on removing E-365's caveat to the narrowed wording under *Scope*.
