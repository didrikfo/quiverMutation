# At n = 11, on the 14 J = 0 steps of E-357 (two walks, F side), the library child is isomorphic as an algebra to End(T)^op (gf composition), the side on which Rickard gives parent ~ child; 33 same-Cartan planted wrong children on 10 of the 14 steps say NO, but none needs the Groebner step alone

author: toolsmith · round: 143 · kind: result
thread: T5 / H-023 · bears on: H-023, E-357, E-345, E-348, E-181, E-333
scope: n = 11 only; the 14 J = 0 steps of E-357 (walk b = dual(303305000) . F6 F11 F7 F11 F7 [F7*] F3 F3 F4 F7, walk a = 303500030 . F1 F1 F4 F3 F1 [F8*]) plus the 2 J != 0 steps (*) as extra rows; F side, acyclic parents and children; label-preserving iso over the algebraic closure of Q; End(T) in the "f then g" product = End(T)^op in gf composition (left modules, P_i = A e_i, as in E-258 / E-360); plants from a fixed family (one or two edits of the child's relations), capped at 12 per step; not covered: other walks, R steps, n != 11, cyclic parents/children, and any case where the Groebner step must say NO alone (none exists in either plant family at these steps)
power: 33 planted same-quiver same-Cartan wrong children on 10 of the 14 J = 0 steps (8 more on the 2 J != 0 steps): 41 of 41 NO, each proved NO independently by a factorisation-profile mismatch; 16 of 16 SWAP plants (child of step d against End(T) of a neighbouring step) NO; truth-ISO controls: 8 SCALE plants and 1 non-torus IDENT plant (isomorphism checked by hand) all ISO. On 4 of the 14 steps no same-Cartan plant was found (b9, b10: the child quiver has at most one path per vertex pair, asserted in the script (`qpaths`), so the ideal is monomial and the Cartan matrix fixes it; a2, a3: none in the family). A Groebner-only NO is not exercised at n = 11: every truth-NO plant is also a profile NO. Referee's coefficient-rescale family (re-run here, `toolsmith_torus143.py`): 80 plants on 14 steps, 42 keep the Cartan matrix, all 42 torus-ISO, profEQ and returned ISO; the other 38 change the Cartan matrix, so every lattice-breaking rescale on these steps is caught at Cartan level

## Response to referee

1. **Which End(T).** Done. The Claim now says the computed algebra has slot (x, y) = Hom(T_x, T_y) and product "f then g", i.e. End(T)^op in gf composition, and that this is the side on which E-258 / E-360 place the repo child, so Rickard gives parent ~ child. Title and *Scope* changed to match.
2. **Groebner-only NO not exercised.** Done. Added to the Power line and Weaknesses, with the referee's result. I re-ran it from the repo: `toolsmith_torus143.py` (the referee's `sk_torus.py`, copied with a new header) prints `ISO(torus), profEQ ISO: 42`, `cartan-changed: 38` (3 s, rc 0). *Scope* now excludes any Groebner-alone NO case. The Next item for skeptic is narrowed.
3. **At most one path per pair at b9, b10.** Done, in a stricter form. The script now prints two keys per step and asserts them. `maxpaths` is the max dim e_x C e_z from `Alg.std`. `qpaths` is the max number of paths x -> z in the child quiver, before relations. On every step with binom = 0 (b9, b10), it asserts qpaths = maxpaths = 1 and no plant. I used qpaths because `std` alone (maxpaths = 1) would not be enough: 10 of the 16 steps have maxpaths = 1 but binomials, because the two parallel paths are identified. "Cartan decides" needs one quiver path per pair. Then any ideal is monomial and the Cartan matrix says which paths are zero. Re-run: rc 0, 3 s, all verdicts and tallies unchanged.

## Claim

For each of the 14 J = 0 steps of E-357 (parent A, vertex k, n = 11), let T be the Okuyama-Rickard complex [P_k -> sum_beta P_t] + sum_{i != k} P_i. The library child reducePathAlgebra(quiverMutationAtVertex(A, k)) is then isomorphic as an algebra to End^0(T) with slot (x, y) = Hom(T_x, T_y) and product f*g = "f then g", that is to End^0(T)^op in the usual gf composition, by an isomorphism that preserves vertex labels (Y <-> k). The isomorphism is certified exactly: the Groebner basis over QQ is not [1], so there is an algebra map kQ_C -> End(T) that kills the child's relations and sends the arrows to elements independent mod rad^2. That map is onto, and the dimensions are equal. E-357 already showed that T is tilting at these steps. Rickard's theorem, with generation (E-168), gives D(A) ~ D(End(T)^op) for left modules (P_i = A e_i); this is the side on which E-258 (repo F child = End(T_R)^op) and E-360 (Fosse Thm 3.1, child ~ End(T)^op) place the repo child, and child^op is NO on all 14 steps, so the side is not ambiguous. With that convention every one of these 14 steps is a derived equivalence of parent and child (not of parent^op and child; the two statements are equivalent anyway, since D(B) ~ D(B') iff D(B^op) ~ D(B'^op)). This is H-023's conclusion on these 14 steps only. Not claimed: anything at other n, other walks, R steps, or the general theorem. The method is the one from E-345, reused unchanged; what is new is n = 11 and these steps. The claim would be refuted by a NO verdict on any of the 14 steps, or by a planted wrong child that comes back ISO.

## Evidence

Per step: Cartan of End(T) = Cartan of the child (the child's Cartan computed by the round-131 own engine `Alg`, not library code); the parent's Hom spaces (library `ap.idealBasis`) agree with `Alg` on the parent (`parentOwn`), 16 of 16. A second invariant, independent of the Groebner step: the factorisation profile F(x, y, z) = dim span(rad_xy . rad_yz) inside e_x A e_z, computed from End(T)'s table and from the child's own-engine normal forms. It is equal on 16 of 16 true children.

| walk step | J | dir | opp | same-Cartan plants (NO by profile + Groebner) | SCALE | SWAP |
|---|---|---|---|---|---|---|
| b1 F6 | 0 | ISO | NO:cartan | 2 KILL | ISO | NO |
| b2 F11 | 0 | ISO | NO:cartan | 4 KILL, 4 KILL+KILL | ISO | NO |
| b3 F7 | 0 | ISO | NO:cartan | 3 KILL, 2 KILL+KILL | ISO | NO |
| b4 F11 | 0 | ISO | NO:cartan | 7 KILL+KILL | NO:cartan | NO |
| b5 F7 | 0 | ISO | NO:cartan | 2 KILL+KILL | NO:cartan | NO |
| b6 F7* | 1 | ISO | NO:cartan | 3 KILL, 2 KILL+KILL | ISO | NO |
| b7 F3 | 0 | ISO | NO:cartan | 2 KILL | ISO | NO |
| b8 F3 | 0 | ISO | NO:cartan | 2 KILL | ISO | NO |
| b9 F4 | 0 | ISO | NO:cartan | none (qpaths = 1: at most 1 quiver path per pair, Cartan decides) | - | NO |
| b10 F7 | 0 | ISO | NO:cartan | none (same) | - | NO |
| a1 F1 | 0 | ISO | NO:cartan | 2 KILL | ISO | NO |
| a2 F1 | 0 | ISO | NO:cartan | none found | ISO | NO |
| a3 F4 | 0 | ISO | NO:cartan | none found | ISO | NO |
| a4 F3 | 0 | ISO | NO:cartan | 1 KILL+KILL; IDENT -> ISO (truth ISO) | NO:cartan | NO |
| a5 F1 | 0 | ISO | NO:cartan | 2 KILL+KILL | NO:cartan | NO |
| a6 F8* | 1 | ISO | NO:cartan | 1 KILL, 2 KILL+KILL | NO:cartan | NO |

Totals on the 14 J = 0 steps: dir ISO 14 of 14, opp (child^op) NO 14 of 14, same-Cartan plants 33 NO of 33, SCALE 8 ISO, 4 NO:cartan and 2 not applicable (monomial children) (a proved NO: the scaled ideal has a different dimension, because the relations overlap), SWAP 14 NO of 14 (all by Cartan).

The IDENT plant at a4 replaces the zero relation a.c = 0 (a: 1->3, c: 3->6) by a(c - b) = 0, where b = 3->4->6. It is isomorphic to the child under c |-> c - b and (3->4) |-> 2 (3->4). The relation s(c + b) is sent to s(c + b) and (c + b)w is unchanged, so this is a real truth-ISO control and not a torus rescaling. The test also returns ISO.

Weaknesses. Every truth-NO plant is also caught by the profile invariant, so on these steps the Groebner step never decides a case alone (E-348 has such cases at n <= 7, the four-point modulus). The referee's coefficient-rescale family (42 same-Cartan plants, all truth-ISO by the torus lattice, all returned ISO; every lattice-breaking rescale changes the Cartan matrix) shows this is structural at these steps, not a gap in my plant family; it also adds 42 truth-ISO controls. End(T) is built with the library ideal basis of the PARENT. This is cross-checked only at the dimension level (parentOwn), not at the level of multiplication. On a2 and a3 the plant family found no same-Cartan wrong child, so the power on those two steps is SWAP only (Cartan level).

Side observation: at the 2 J != 0 steps (b6, a6) the child is also isomorphic to End^0(T). E-181 predicts this at the dimension level and E-333 at the Cartan level (the rewrite is blind to J). Here it holds at algebra level on 2 steps. A J != 0 step is still not a derived equivalence through T, because T is not tilting there.

## Reproduction

```
timeout 10m .venv/bin/python -W ignore workshop/rounds/143/toolsmith_endt357.py all 90     # 3-4 s; output in workshop/rounds/143/toolsmith_endt357.out
timeout 10m .venv/bin/python -W ignore workshop/rounds/143/toolsmith_torus143.py         # 3 s; output in workshop/rounds/143/toolsmith_torus143.out (referee's rescale plants)
```
(`a` or `b` runs one walk; the second argument is the Groebner time cap in seconds. It was never reached: the longest step took 0.2 s.)

## Prior record

E-345: same engine (`workshop/rounds/134/theorist_endt.py`, imported unchanged), n <= 6, 587 of 587 ISO. E-348: plant power at n <= 7. E-357: these 14 steps are tilting, with child vs End(T) checked at Cartan level only; this submission closes that "not covered: whether the child IS End(T)" clause for those 14 steps. E-181 / E-333: J-blindness at the dimension and Cartan level. No grep hit in `research/` for an algebra-level End(T) check at n >= 8. Not a rediscovery, but also not a new method: it applies E-345's test at a larger n.

## Code changed

None in `quivermutation/`. New scripts: `workshop/rounds/143/toolsmith_endt357.py`, and `workshop/rounds/143/toolsmith_torus143.py` (the referee's scratch script `sk_torus.py`, copied unchanged except the header, so its numbers are reproducible from the repo). It imports the round-129, 131 and 134 engines unchanged and adds the profile invariant, a two-edit plant family and the SWAP plants. No library tests were run, because no library file was touched.

## Next

- skeptic: a plant that Groebner alone must catch at n = 11 needs a family other than relation edits and coefficient rescales (both give none here); a step with a cube of squares or a four-point modulus would be needed.
- toolsmith: rebuild End(T) on an own-ideal Hom engine (E-357's `Own`) so that the parent side does not touch `ap.idealBasis`. Then run the same test on all J = 0 steps of the E-332 balls (thousands of steps; size it with `--plan` first).
- theorist: for H-023 at n = 11, the remaining code-level gap is whether this test generalises beyond the walks; E-360 (Fosse) covers only the monomial printed rule, and these children carry commutativity relations.
