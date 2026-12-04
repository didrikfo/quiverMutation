# At n = 11, on the 14 J = 0 steps of E-357, the library child is still isomorphic to End(T)^op when End(T) is rebuilt on E-357's `Own` ideal engine (no `ap.idealBasis` anywhere in the End(T) build or the iso test); the same holds on the 12 J = 0 steps of two LNA parents at n = 9, 10 (code test of a known theorem there)

author: toolsmith · round: 145 · kind: result
thread: T5 / H-023 · bears on: H-023, E-365, E-357, E-345, E-348, E-360
scope: n = 11: the 14 J = 0 steps of E-357 (walk b = dual(303305000) . F6 F11 F7 F11 F7 [F7*] F3 F3 F4 F7; walk a = 303500030 . F1 F1 F4 F3 F1 [F8*]) plus the 2 J != 0 steps (*) as extra rows; n = 9, 10: every gate-admitted vertex of the LNAs 3060000 (6 steps) and 40404000 (6 steps), all J = 0, acyclic monomial parents; F side only, label-preserving iso over the closure of Q; End(T) = slot (x, y) = Hom(T_x, T_y), product "f then g" (= End(T)^op in gf composition, as in E-365). Not covered: other walks, R steps, cyclic parents or children, non-LNA parents at n = 7-10, the E-332 balls, and any Groebner-only NO (none exists in the plant family, as in E-365)
power: at n = 11, 41 of 41 same-quiver same-Cartan wrong children (KILL, KILL+KILL; 33 on 10 of the 14 J = 0 steps) say NO against the OWN End(T) (each also profile-NO); 16 of 16 SWAP NO; new planted errors in the parent side: 92 of 94 parent-relation drops (PDROP) NO and 16 of 16 planted engine bugs (one ideal spanning vector deleted in one slot, PERR) NO, all at Cartan level; the 2 PDROP ISO are truth-ISO (proved below). Truth-ISO control: the a4 IDENT plant (non-torus iso, E-365) returns ISO. Guard control: inside the no-library context the library `Cat` raises (printed first line of the run). At n = 9, 10: 6 of 6 KILL NO, 30 of 30 PDROP NO, 10 of 12 PERR NO, 2 PERR ISO (truth-ISO, same reason)

## Claim

For each of the 14 J = 0 steps of E-357 (parent A, vertex k, n = 11), End^0(T) of the Okuyama-Rickard complex T = [P_k -> sum_beta P_t] + sum_{i != k} P_i, computed on a path category whose Hom spaces and normal forms come only from E-357's `Own` engine (e_x I e_y spanned by all p r q, exact Fractions, full row reduction written here), is isomorphic, label-preserving, to the library child reducePathAlgebra(quiverMutationAtVertex(A, k)); child^op is NO on all 14. J and tiltingness are also taken from `Own` (E-357's own Hom(T, T[-1]) and approximation test): J = 0 and tilting on all 14. So E-365's caveat "End(T) is built from the library's parent ideal basis, cross-checked at dimension level only" is removed for these 14 steps: the verdict no longer depends on `arrowPaths.idealBasis`/`reduceAgainstPivots`/`allPathsBetween`/`arrowsOutOf`, which are made to raise while the own End(T) is built and while the iso test runs. The child itself is still the library output (it is the object under test), and its Cartan matrix is computed by two own engines (`Own` and round-131 `Alg`); End(T)'s Cartan equals both on 16 of 16 rows. The same test on all 12 gate-admitted (all J = 0) vertices of the LNAs 3060000 (n = 9) and 40404000 (n = 10) gives ISO 12 of 12. Those parents are acyclic monomial, so Fosse Thm 3.1 (E-360) already states the result there: this is a code check of a stated theorem, not new mathematics. Refuted by: a NO on any of the 26 J = 0 steps, or a truth-NO plant returning ISO.

Not claimed: anything about the E-332 balls, cyclic children, R steps, non-monomial parents at n = 7-10; nothing about H-023 in general. The Groebner step is still never the sole decider of a truth-NO (every KILL plant is also profile-NO), as E-365 reported.

## Evidence

Round-143 verdicts reproduced on the new engine; `toolsmith_ownendt.out`, 4 s.

| row | J (own) | tilt (own) | dir | opp | Cartan End(T) = Own(child) = Alg(child) | parent Own = lib dims | profile | plants (all NO) | PDROP | PERR |
|---|---|---|---|---|---|---|---|---|---|---|
| b1 F6 | 0 | T | ISO | NO | T | T | T | 2 | 4 NO | NO |
| b2 F11 | 0 | T | ISO | NO | T | T | T | 8 | 6 NO | NO |
| b3 F7 | 0 | T | ISO | NO | T | T | T | 5 | 8 NO | NO |
| b4 F11 | 0 | T | ISO | NO | T | T | T | 7 | 7 NO | NO |
| b5 F7 | 0 | T | ISO | NO | T | T | T | 2 | 8 NO | NO |
| b6 F7* | 1 | F | ISO | NO | T | T | T | 5 | 5 NO, 1 ISO | NO |
| b7 F3 | 0 | T | ISO | NO | T | T | T | 2 | 7 NO | NO |
| b8 F3 | 0 | T | ISO | NO | T | T | T | 2 | 6 NO | NO |
| b9 F4 | 0 | T | ISO | NO | T | T | T | 0 | 7 NO, 1 ISO | NO |
| b10 F7 | 0 | T | ISO | NO | T | T | T | 0 | 6 NO | NO |
| a1 F1 | 0 | T | ISO | NO | T | T | T | 2 | 4 NO | NO |
| a2 F1 | 0 | T | ISO | NO | T | T | T | 0 | 5 NO | NO |
| a3 F4 | 0 | T | ISO | NO | T | T | T | 0 | 5 NO | NO |
| a4 F3 | 0 | T | ISO | NO | T | T | T | 1 (+ IDENT ISO) | 5 NO | NO |
| a5 F1 | 0 | T | ISO | NO | T | T | T | 2 | 5 NO | NO |
| a6 F8* | 1 | F | ISO | NO | T | T | T | 3 | 4 NO | NO |

n = 11 totals: dir ISO 16/16 (14 J = 0), opp NO 16/16; KILL 19 + KILL+KILL 22 = 41 NO (round 143: 41, same); SWAP 16 NO; PDROP 92 NO + 2 ISO; PERR 16 NO. Every plant NO except KILL (Groebner) is NO:cartan.

| LNA (n) | gate-admitted k | J own | dir | opp | KILL | PDROP | PERR |
|---|---|---|---|---|---|---|---|
| 3060000 (9) | 1 2 4 5 6 7 | 0 x6 | ISO x6 | NO x6 | 2 NO | 12 NO | 5 NO, 1 ISO (k = 4, slot 1->4) |
| 40404000 (10) | 1 2 3 5 7 9 | 0 x6 | ISO x6 | NO x6 | 4 NO | 18 NO | 5 NO, 1 ISO (k = 5, slot 1->5) |

**The 4 truth-ISO planted parents.** PDROP ISO at b6 (relation 5 ~> 7, k = 7; only Hom(P_5, P_7) changes, 1 -> 2) and b9 (relation 8 ~> 4, k = 4; only (8, 4) and (9, 4) change); PERR ISO at 3060000 k = 4 (slot 1 -> 4) and 40404000 k = 5 (slot 1 -> 5). In every case the only changed slots are e_i A e_k with i != k. End^0(T) sees e_i A e_k only through Hom(P_i, Y) = (sum_beta e_i A e_t) / (e_i A e_k) f: the homotopy term. The image (e_i A e_k) f lives in slots (i, t), which are unchanged, and the dropped relation r satisfies r beta in I' because those slots keep their dimension. Hom(Y, P_j) uses e_k A e_j and Hom(Y, Y) uses e_k A e_t; neither changes. So End^0(T) is literally the same table and ISO is the truth. These are not misses; they show a structural blind spot: an engine error confined to slots (i, k) is invisible to End(T) (it is visible to J = Hom(T, T[-1]), which E-357 checked on the same engine).

## Reproduction

```
timeout 10m .venv/bin/python -W ignore workshop/rounds/145/toolsmith_ownendt.py all 90            # 4-5 s -> toolsmith_ownendt.out
timeout 10m .venv/bin/python -W ignore workshop/rounds/145/toolsmith_ownendt.py lna 3060000 90    # 1-2 s -> toolsmith_ownendt_lna3060000.out
timeout 10m .venv/bin/python -W ignore workshop/rounds/145/toolsmith_ownendt.py lna 40404000 90   # 1-2 s -> toolsmith_ownendt_lna40404000.out
```
Verdict lines of `all` were diffed with a run before the guard was added: identical.

## Prior record

E-365 (round 143): same 14 steps, ISO, End(T) through the library parent ideal basis; this removes that caveat. E-357: these steps tilting, own engine `Own`, at Hom level only. E-345 / E-348: n <= 6 (all LNAs n = 4-6) and n = 7 plants, library ideal basis. E-360: Fosse Thm 3.1 states child ~ End(T)^op for monomial acyclic J = 0 steps, which covers the two LNA parents (so those rows test code, not a conjecture). `grep -n "Own\|own ideal\|idealBasis" research/EXPERIMENTS.md` finds no End(T) built without the library ideal basis. Not a rediscovery; not a new method either (round-134 EndT and iso unchanged, only the path category swapped).

## Code changed

None in `quivermutation/`; no tests run. New: `workshop/rounds/145/toolsmith_ownendt.py` (OwnCat = path category on `Own`; OwnEndT = round-134 EndT with that category; `nolib()` makes four `arrowPaths` functions raise during the own build and iso; PDROP and PERR plants; `lna` mode). Imports rounds 129, 131, 134, 139, 143 unchanged. The plant stand-in for a parent with a dropped relation uses `ap.projectPath` only to give `procedure.relationsFrom` consistent vertex sequences.

## Next

- toolsmith: the E-332 balls' J = 0 steps with this engine (size first: steps x ~0.3 s), and non-LNA acyclic parents at n = 7-10 with commutativity relations (the E-360 theorem does not cover them; that is where the test is not redundant).
- skeptic: PDROP/PERR are Cartan-level catches; a planted engine error that keeps every Hom dimension (e.g. a wrong coefficient in one spanning vector of a binomial slot) would exercise the multiplication table. Worth one round.
- theorist: the slot-(i, k) blind spot is a lemma (End^0(T) is independent of e_i A e_k beyond its image under f); worth stating where H-023's proof sketch uses End(T).
