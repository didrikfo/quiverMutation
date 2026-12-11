# At n = 11, on the 16 E-357 steps (two walks, F side), a non-author End(T) rebuild reproduces `certify()`'s Hom dimensions on 16 of 16 rows and its multiplication table exactly up to an explicit change of basis; planted tables are rejected (ASSOC 16/16, COMP 15/15) and planted non-chain basis vectors are reported NO (21/21)

author: skeptic · round: 151 · kind: result
thread: T5 / H-023 · bears on: H-023, E-377 (Steps 3-4), E-365, E-368, E-371, E-380
scope: n = 11 only; the 16 rows of `toolsmith_si_cert.out` (walk b = dual(303305000) . F6 F11 F7 F11 F7 F7* F3 F3 F4 F7, walk a = 303500030 . F1 F1 F4 F3 F1 F8*; * = the J = 1 rows b6, a6). F side, acyclic parents. Inputs are the library's: the walk, the parents and children come from `quiverMutationAtVertex` + `reducePathAlgebra`, the presentations from `procedure.relationsFrom`. So an error in the library child, or in the parent's recorded relations, would hit both codes equally. Homotopy invariance of TRAN is exercised on 2 rows only (b5, a3). What is rebuilt: Hom_K(T_X, T_Y) dims, the composition table, unit, associativity, rad / rad^2 / rad^3, composition ranks. What is NOT rebuilt: the iso verdict (round-134 Groebner `iso`) against the child, the opp verdict, J and S_i (`fosse`), so `certified` itself is not rebuilt; only the table it rests on.
power: planted tables on toolsmith's own table, Hom dimensions kept. ASSOC (one structure constant changed, chosen to break associativity): NO on 16/16 rows, by both the basis-free test and the transport test. COMP (one nonzero product a.b set to 0, associativity kept, so `certify`'s assoc check would pass it): NO on 15/15 by the basis-free test (composition rank, and rad^2 on 13 rows) and by transport. At b8 no single product can be zeroed with associativity kept, so that row has no COMP plant. Over-strictness control SCALE (one basis element rescaled consistently, so the table is isomorphic and the truth is SAME): basis-free SAME on 16/16; transport NO on 16/16, correct, because the stated basis no longer carries the stated table. CHAIN (one non-cycle variable added to a toolsmith basis vector; truth NO): `NO:chain` on 16/16 diagonal (End(T_k)) plants and 5/5 off-diagonal ones (the other 11 rows have no off-diagonal slot with a non-cycle variable). HSHIFT (a boundary added to a basis vector; truth SAME): SAME on the 2 slots where it can be done (b5, a3). PDROP (my End(T) built on the parent with one relation generator dropped, compared with toolsmith's dims on the true parent): DIFF on 92 of 94; on the other 2 the parent changes but the End(T) dims coincide (tables not compared there). PDROP is a control on the new code, not new power: it reproduces E-368's parent-side plant count.

## Response to referee

Review by scholar, verdict minor revision. All three required items done, plus the optional control.

1. **Non-chain basis vector now a verdict, not a crash.** `transport` catches the new `NotChain` exception from `coords` and returns `NO:chain(X,Y)`. The main run is otherwise unchanged: its output re-ran identical to `skeptic_endtab.out` apart from timings. Control rows are in `skeptic_endtab_ctrl.out`, made by the new `skeptic_endtab_ctrl.py`, which prints its key on line 1. I planted one non-cycle variable on toolsmith's basis vector 0 in the first diagonal slot of each row, and in the first off-diagonal slot where one exists. Result: `NO:chain` on 16/16 diagonal plants and 5/5 off-diagonal plants (b5, b7, a3, a4, a5). The sentence "a basis map that is not a chain map fails it" is now true as a printed verdict.
2. **PDROP.** Prior record and the power line now say that 92/94 reproduces E-368's parent-side count. It is a control on my code and adds no power.
3. **Where homotopy matters.** I confirm the referee's count independently. A nonzero homotopy span occurs on 12 of 16 rows (0-6 slots per row). Only b5 (slot 5->7) and a3 (slot 3->4) have a slot where the span is nonzero and Hom != 0. On every other row, a slot with homotopies has a zero quotient. So TRAN tests homotopy invariance only on b5 and a3, and the HSHIFT control (basis vector 0 + a boundary) gives SAME on both. This sentence is in Evidence, and the *Scope* line now says it.

The claim stands as stated. The changes are to the title (CHAIN control added), the scope (homotopy only tested on 2 rows) and the power line.

## Claim

From the parent's quiver and relation generators, my code (`skeptic_endtab.py`) builds:
- the path category kQ/I. It uses its own Fraction elimination, with pivots on the shortest path; round 145's `OwnCat` pivots on the longest.
- T = T^+_k = [P_k -> (+) P_t] (+) P_i.
- chain maps modulo homotopy.
- the End(T) multiplication table.

It imports nothing from `workshop/rounds/` for the rebuild. `toolsmith_si.certify` is called only to obtain the table under test.

On all 16 rows of `toolsmith_si_cert.out`:
1. Every Hom(T_X, T_Y) dimension equals `certify`'s `cartanEnd`. This includes the 2 J = 1 rows.
2. My End(T) Cartan equals the child's Cartan, computed by my engine from the child's presentation, in the same orientation (label-preserving, not transposed).
3. My table is unital and associative.
4. Every basis-free invariant I compute agrees between my table and toolsmith's: dims, unit, non-associative triples (0), composition rank of each radical slot triple, and dim rad^2 and rad^3 per slot.
5. The strongest check is transport. Toolsmith's basis chain maps were re-expressed in my quotient coordinates. Each of them is a chain map in my arithmetic, the change of basis Phi is invertible on every slot, and Phi carries toolsmith's structure constants exactly onto mine: 0 mismatched products on 16 of 16 rows.

So the table `certify` feeds to `iso` is the true End^0(T), as far as a second implementation of the same recipe can say. It follows that `certify`'s ISO verdicts (14 cert True, 2 cert False because J = 1) are verdicts about the true table. It does not follow that `iso` itself is right: that is still author-only. Nor does this say the library child is right independently of the library: the inputs are shared.

What would refute this: a slot where my dims differ, or a product where transport fails, on any of the 16 rows when it is re-run.

**Caveat on independence.** I read round 134's `EndT` and round 145's `OwnCat` to learn the output format. My code follows the same mathematical recipe: the same T, the same (degree, i, j, path) variable layout, and "f then g" composition by concatenation. The implementation is separate: normal form, kernel, quotient coordinates, composition, associativity and radical are all my own. Call it a non-author re-implementation, not a clean-room one.

## Evidence

`workshop/rounds/151/skeptic_endtab.out` (7 s), one row per step:

| row | k | sum dims | dims = certify | child Cartan | unit / nonassoc (mine) | certify: iso, cert | INV | TRAN | ASSOC | COMP | SCALE inv / tran |
|---|---|---|---|---|---|---|---|---|---|---|---|
| b1 F6 | 6 | 36 | EQ | = C | T / 0 | ISO, True | SAME | SAME | NO | NO | SAME / NO |
| b2 F11 | 11 | 34 | EQ | = C | T / 0 | ISO, True | SAME | SAME | NO | NO | SAME / NO |
| b3 F7 | 7 | 36 | EQ | = C | T / 0 | ISO, True | SAME | SAME | NO | NO | SAME / NO |
| b4 F11 | 11 | 40 | EQ | = C | T / 0 | ISO, True | SAME | SAME | NO | NO | SAME / NO |
| b5 F7 | 7 | 42 | EQ | = C | T / 0 | ISO, True | SAME | SAME | NO | NO | SAME / NO |
| b6 F7* | 7 | 37 | EQ | = C | T / 0 | ISO, False (J=1) | SAME | SAME | NO | NO | SAME / NO |
| b7 F3 | 3 | 33 | EQ | = C | T / 0 | ISO, True | SAME | SAME | NO | NO | SAME / NO |
| b8 F3 | 3 | 31 | EQ | = C | T / 0 | ISO, True | SAME | SAME | NO | (none) | SAME / NO |
| b9 F4 | 4 | 31 | EQ | = C | T / 0 | ISO, True | SAME | SAME | NO | NO | SAME / NO |
| b10 F7 | 7 | 34 | EQ | = C | T / 0 | ISO, True | SAME | SAME | NO | NO | SAME / NO |
| a1 F1 | 1 | 40 | EQ | = C | T / 0 | ISO, True | SAME | SAME | NO | NO | SAME / NO |
| a2 F1 | 1 | 42 | EQ | = C | T / 0 | ISO, True | SAME | SAME | NO | NO | SAME / NO |
| a3 F4 | 4 | 43 | EQ | = C | T / 0 | ISO, True | SAME | SAME | NO | NO | SAME / NO |
| a4 F3 | 3 | 50 | EQ | = C | T / 0 | ISO, True | SAME | SAME | NO | NO | SAME / NO |
| a5 F1 | 1 | 52 | EQ | = C | T / 0 | ISO, True | SAME | SAME | NO | NO | SAME / NO |
| a6 F8* | 8 | 45 | EQ | = C | T / 0 | ISO, False (J=1) | SAME | SAME | NO | NO | SAME / NO |

The certify columns reproduce `toolsmith_si_cert.out` line for line: 14 cert True and 2 False, all ISO. Plant tally: ASSOC (NO, NO) 16; COMP (NO, NO) 15; SCALE (SAME, NO) 16. ASSOC is caught by my associativity count (on b7 and b8 also by composition rank). COMP is caught by composition rank, plus rad^2 on 13 rows, and so is invisible to `certify`'s own assoc gate. PDROP (`skeptic_endtab_pdrop.out`): 92 DIFF, 2 EQ with the parent changed, 0 redundant drops.

Where homotopy matters: nonzero homotopies occur on 12 of 16 rows, but only b5 and a3 have a slot where the quotient by homotopy is nonzero and visible. So TRAN tests homotopy invariance only there, and the HSHIFT control is SAME on both (`skeptic_endtab_ctrl.out`). Elsewhere, "modulo homotopy" enters only through the dims.

Why transport is a real test: it needs only toolsmith's basis vectors (paths with coefficients) and their M. Reducing those paths into my normal form, and solving modulo my homotopy span, uses none of toolsmith's code. A product that is wrong on one basis pair fails it with `NO:k products`. A basis map that is not a chain map fails it with `NO:chain(X,Y)` (control CHAIN: 21/21).

The a4 row matters here. E-378 found a second isoclass B' at a4 with the same Cartan and profile. Transport fixes End(T) at a4 to the exact table, not merely to the isoclass, so the B'/child question at a4 rests only on `iso` (Groebner), as E-371 said.

**Could not do this sitting:**
- (i) an own iso check from my table to the child presentation. I compared the Cartan only, which E-371/E-378 show is not enough at a4.
- (ii) own J, S_i and H[m], so `certified` as a whole is not rebuilt.
- (iii) a hand computation of any table.
- (iv) inputs independent of the library walk and `relationsFrom`.
- (v) the n = 12 exit steps of E-379 and the n = 9, 10 LNA rows of E-368.

## Reproduction

```
timeout 10m .venv/bin/python -W ignore workshop/rounds/151/skeptic_endtab.py all     # 7 s -> skeptic_endtab.out
timeout 10m .venv/bin/python -W ignore workshop/rounds/151/skeptic_endtab.py pdrop   # 1 s -> skeptic_endtab_pdrop.out
timeout 10m .venv/bin/python -W ignore workshop/rounds/151/skeptic_endtab_ctrl.py     # 1 s -> skeptic_endtab_ctrl.out (CHAIN, HSHIFT, homotopy counts)
```

## Prior record

- E-365 and E-368 (toolsmith, rounds 143 and 145) build End(T) and test ISO, and E-380 (round 150) rebuilt `cohom()`/`torsion()` by a non-author. E-380's Scope says outright that "the End(T)-table side is still only rebuilt by its round-146 author". This submission closes that gap at the table level, on the same 16 rows.
- Not new: the dims, ISO and associativity numbers themselves. They agree with E-368. Nor is PDROP's 92/94: it reproduces E-368's parent-side plant count and serves as a control on my code.
- New: a second implementation agrees on every structure constant, after an explicit change of basis.
- E-371/E-378 (a4 has a second orbit) make clear that the remaining author-only piece, `iso`, is load-bearing at a4.
- Nothing in RETRACTIONS.md concerns End(T) tables.

## Code changed

None in the library or tests. New: `workshop/rounds/151/skeptic_endtab.py` and its outputs `skeptic_endtab.out` and `skeptic_endtab_pdrop.out`. Then, in response to the referee: `transport` returns `NO:chain` and no longer raises, and there is a new `skeptic_endtab_ctrl.py` with its output `skeptic_endtab_ctrl.out`. While I was running, `quivermutation/procedure.py` and `tests/test_procedure.py` showed uncommitted changes in the tree. These are not mine: the procedure.py diff is docstring-only, and I did not open the test file.

## Next

- Toolsmith or theorist: a non-author `iso` (my table -> child presentation: arrows to rad/rad^2 representatives, relations checked, surjective). With that, `certify` would be fully second-sourced except for J and S_i. It is most needed at a4.
- Experimentalist: in the n = 7-10 ball, run `skeptic_endtab.py`'s `EndTab` + `transport` as a cross-check next to `certify` (it is acyclic only).
- Chair: E-377 Step 3-4's End(T) table at n = 11 can now be cited as non-author-replicated. The iso step cannot.
