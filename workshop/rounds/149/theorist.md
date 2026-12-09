# H-023 chain: on gate-admitted J = 0 steps S_i = 0 and T is tilting (proved), Fosse 3.1 and Keller 3.12 are cited, and "library child = Fosse's rule" is the one missing step; of E-371's open rows, b5 and a5 are rigid and a4 has exactly one extra isoclass, which only the Groebner step rejects

author: theorist · round: 149 · kind: proof
thread: T5 / H-023 · bears on: H-023, E-369, E-360, E-368, E-371, E-359
scope: chain: every gate-admitted step (procedure.isMutable, default flags) of a finite-dimensional Lambda = kQ/I (I admissible, any ideal, any n) with J = 0. Rigidity: n = 11, the three rows b5, a4, a5 of E-368 only (F side, child quiver and Cartan as built by the library); the orbit classification is by hand, and the machine run checks every orbit (one value per orbit suffices, by invariance). Non-isomorphism at a4 holds for all algebra isomorphisms. Not covered: a proof of Step 4 (the code); Fosse's proof of Thm 3.1 (Lemma 5.7 etc., not refereed); the D(Mod) -> D^b(mod) form of Rickard (UNVERIFIED); cyclic children; R steps.

## Response to referee

1. **Keller source, reproducible.** Done by fetch-and-count, not by saving the source: `theorist_keller.py` (reproduction below) parses `\newtheorem`, takes the 7 environments sharing the `theorem` counter (reset per `\section`), and prints `thm:Rickard at l. 1047; section 3 starts l. 490 ... 12 -> Thm 3.12` (`theorist_keller.out`, with the e-print's sha256 `3cfffa81...884b`). No `\section*` occurs in the source.
2. **Orbit completeness.** Added under the table. Cartan, irr, profile and the iso verdict are constant on orbits of the automorphism group of kQ_c. So the table checks each orbit completely; it is not a sample. "No other two-path slot" is confirmed by the referee's independent parallel-path census (same list). "Every other profile entry is automatic" (a4) is confirmed by the machine row of each orbit. The old weakest step is retired; the new one is the hand orbit classification.
3. **All isomorphisms at a4.** Added. `theorist_aut.py` finds no nontrivial automorphism of Q_c at a4 (b5 and a5 have one swap each, which is not needed there). An algebra isomorphism B -> B' of basic algebras sends the primitive idempotents to a conjugate complete set. After an inner automorphism it maps e_x to e_{σ(x)} for a quiver isomorphism σ, so σ = id, and it is label-preserving. The kernel-coincidence invariant then separates the two orbits under every isomorphism.
Title shortened (the referee's wording note); scope updated for items 2 and 3.
power: Step 1: on the cyclic control a: 0->1, b: 1->0, I = (aba, bab), i = 0, J = 0 and S_0 = <ab> != 0 (E-369). There the gate says NO (False), and with `allowCycleAbove=True` it says yes, so the refusal is what does the work. Rigidity: the method says NO (not rigid) at a4, where NO is the truth. 3 of 3 coincident-orbit algebras have Cartan, irr and profile equal and get NO:groebner. Non-isomorphism is proved by an invariant, not by Groebner. At b5 and a5, degenerate parameters give profile-NO and mismatched lines give NO:cartan, both as predicted. 13 of 13 same-orbit values give ISO.

## Claim

**Chain.** Let i be admitted by the gate, i.e. (G1) no arrow i -> i, (G2) an arrow out of i, (G3) no oriented cycle with a path to i (`hasCycleUpstream`, i itself included). Suppose also J = 0, where J is the record's J: the summands j != i. Then:

| step | statement | status (hypothesis used) |
|---|---|---|
| 1 | S_i = 0 | **proved** here (G3 only; any ideal I) |
| 2 | Hom(P_i^*[1], Lambda) = J (+) S_i = 0, and the J the code computes is that J | **proved**: L1 of E-369 (G1, G2), plus one line here (G3) |
| 3 | T = Lambda/P_i (+) P_i^* is tilting | **proved**: Fosse Thm 4.3 (matched, l. 391), proof rechecked. Only J = 0 and G1 are needed; S_i never enters |
| 4 | library child (reducePathAlgebra o quiverMutationAtVertex) = Fosse's printed rule m_i(Q) | **exact missing step**: computational only |
| 5 | m_i(Q) ~= End(T)^op | **cited**: Fosse 2112.08129v2 Thm 3.1 (matched, l. 136; hypotheses G1 + Step 2). Proof not refereed |
| 6 | End(T)^op ~der Lambda | **cited**: Keller math/0601185v5 Thm 3.12 (Rickard), matched in LaTeX this round. The D^b(mod) form is UNVERIFIED |

So H-023 = Step 4 + two citations. At the 14 n = 11 steps (and the 12 at n = 9, 10), E-368 replaces Steps 4 + 5 by a machine certificate, child ~= End(T)^op.

**Rigidity (E-371's open rows).** Take B = kQ_c/I', where Q_c is the child quiver (same irr), with the child's Cartan matrix and the child's factorisation profile.
- At b5 and at a5, every such B is isomorphic to the child by a label-preserving isomorphism.
- At a4, such B fall into **exactly two** isoclasses: the child's, and one more. The second has the same Cartan matrix, irr and profile and an associative table, and is not isomorphic to the child. The E-368 test rejects it by the Groebner step alone (NO:groebner, 3 of 3).

So E-371's "no Groebner-only plant" holds on 13 of 14 steps (11 by the H_2 lemma, b5 and a5 here). At a4 a sense-(ii) Groebner-only plant exists, and the test catches it.

Not claimed: Step 4 for any step beyond those machine-checked; anything for cyclic children or R steps. The claim is refuted by:
- a gate-admitted step with i on a cycle;
- an ideal I' at b5 or a5 that passes Cartan, irr and profile and is NOT a torus image of the child's ideal;
- a third isoclass at a4.

## Evidence

**Step 1 (S_i as a local per-vertex condition).** Write paths in traversal order. Define μ_i : e_i (rad Lambda) e_i -> (+)_{α: i -> t(α)} e_i Lambda e_{t(α)} by y |-> (yα)_α. The domain is the classes of closed paths at i of positive length. Then S_i = ker μ_i (E-369's j = i summand). This is local: it depends only on the closed paths at i and the arrows out of i.
- A positive-length closed path at i puts i in a nontrivial strong component, so i lies on an oriented cycle, which G3 refuses.
- Hence e_i (rad Lambda) e_i = 0 and S_i = 0, for every ideal.
- The sufficient condition e_i Lambda e_i = k e_i of E-369 therefore always holds on gate-admitted steps.

`theorist_si.py`: on the 16 E-368 rows gate True and vertex on no cycle (16 of 16); the cyclic control gives gate False, and True with `allowCycleAbove`.

This is E-369's remark "the library is not exposed (E-359)", made exact. Consequence: STATE's "S_i never computed" is moot for gate steps, because S_i is identically 0 there. A toolsmith S_i computation tests code only, or tests `allowCycleAbove` / Step 1's G3.

**Step 2.** L1 (E-369, scholar and referee, machine-checked on 265 vertices) gives Hom(P_i^*[1], Lambda) = J (+) S_i under G1 and G2. It is a two-term complex against degree 0, with no homotopies. I re-read the four lines and they hold.

The code computes the same J. `isTiltingAtVertex` and E-357's own Hom enumerate vertex-simple paths j ~> i. Under G3 every path into i is vertex-simple, because a repeated vertex would give a cycle upstream of i.

**Step 3.** Fosse's proof (l. 395-412) needs four vanishings. I checked each from the triangle P_i^* -> (+)P_t(α) -> P_i -> P_i^*[1]:
- Hom(T, T[1]) = 0 from the approximation, using G1: a path out of i starts with an arrow α.
- |m| >= 2 vanishes by degrees.
- Hom(Lambda/P_i [1], T) = 0 by degrees.
- Hom(P_i^*[1], T) = J (+) ker(Hom(P_i^*[1], (+)P_t) -> Hom(P_i^*[1], P_i)), which lies inside J. The S_i part maps to P_i, not a summand of T.
So T is tilting <=> J = 0, given G1 (agrees with Ladkani 2.3(c) as the library cites it). S_i matters only as a hypothesis of Fosse's Thm 3.1 (Step 5).

**Step 5.** Theorem numbering in Fosse: `\newtheorem{theorem}{Theorem}[section]`, with lemma and observation sharing the counter. l. 136 is the first theorem in Section 3, so 3.1. l. 391 follows Lemma 4.1 and Observation 4.2, so it is Theorem 4.3. Both match E-360 and E-369.

**Step 6.** Keller math/0601185v5 (not saved in the repo; fetch-and-count in Reproduction, `theorist_keller.out`), l. 1047, `\label{thm:Rickard}`. It is the 12th environment on the shared theorem counter after `\section{The derived category of a dg category}` (l. 490, Section 3), so **Thm 3.12**. Statement: for dg categories A, B with homology in degree 0, D(A) ≃ D(B) iff D(B) has a tilting subcategory T (compact generators, no self-extensions) with H^0(A) ≃ T.

Apply it with T = {T} (Step 3) and A = End(T). Keller's D is of right modules (l. 498-506), so D(Mod-End(T)) ≃ D(Mod-Lambda).

Side check: for left Lambda-modules, Hom(T, -) is a right End(T)-module, so the left Lambda-modules correspond to left End(T)^op-modules. At T = Lambda this gives End(Lambda)^op ~= Lambda, which is E-369's side. The passage to D^b(mod) (Rickard 1989) was not read, so it is UNVERIFIED. For acyclic parents, compact objects = K^b(proj) = D^b(mod), which is enough for every Cartan-level invariant.

**Step 4 (missing).** Statement needed: for every gate-admitted (Q, I) with J = 0, reducePathAlgebra(quiverMutationAtVertex(Lambda, i)) ~= m_i(Q), label-preserving. Evidence so far:
E-193 proves step 7 of the procedure only; E-345 / E-348: 587 of 587 steps at n <= 6; E-365 / E-368: 14 + 12 steps at n = 9-11, which bypass Steps 4-5.

Nothing proves it in general. It is a code-correctness statement, and a proof would be a line-by-line match of `procedure.mutateAtVertex` with Fosse's Steps 1-7, plus "reduction preserves the isoclass".

**Rigidity, common setup.** The Cartan matrix is unitriangular, so B is directed with End(T_X) = k. Lifting a basis of rad/rad^2 slot by slot (same irr) gives B = kQ_c/I' with I' admissible. Then I' = (+) I'_xz, with I'_xz a subspace of the path space kQ_xz of codimension C(x, z).
- One-path slots: I'_xz is fixed by C.
- Two-path slots with C = 1: I'_xz is a line in P^1, written [u:v] for "u·(path 1) + v·(path 2) lies in I'".
- An arrow pre- or post-composed maps the two-path space of one slot bijectively onto the next one. Since I' is an ideal, adjacent lines are therefore equal.

**b5.** The diamond is 11 -> {4, 6} -> 7, with tails 10->9->8->5->11 and 7->3->2->1.
- The two-path slots with C = 1 are (5,7), (5,3), (5,2), (11,3), (11,2). Prepending 5->11 and appending 7->3 or 3->2 make all five lines one line ℓ.
- (11,7) has C = 2 and the rest have C = 0.
- The profile entries F(5,4,7) = F(5,6,7) = 1 say neither path lies in I', so ℓ = [1:λ] with λ ≠ 0.
- Each λ is realised (the child's ideal with coefficient λ), and scaling the arrow 6->7 by λ maps I_1 onto I_λ. One isoclass. Uses: Cartan, irr, and two profile entries. The skeptic's sketch (round 146) is this argument. The "kernel lines coincide" step is forced by the ideal property; Hom(5,3) = 1 is not needed for it.

**a5.** The same argument with the diamond 3 -> {4, 1} -> 6, tails 2->5->3 and 6->...->11.
- The lines at (3,9), (3,10) and (5,6..10) are one line.
- F(5,4,6) = F(5,1,6) = 1 make it [1:λ] with λ ≠ 0.
- Scaling 1->6 maps it to the child's line. So a5 is rigid.

**a4 (not rigid).** Hom(3,6) has the arrow β: 3->6 and the path γδ: 3->4->6. Let α: 1->3, ε: 5->3 and w: 6->7->8->9.
- The lines are m := ℓ(3,9) = ℓ(3,10) = ℓ(5,6..10), using ε and appending, and l1 := ℓ(1,6) = ℓ(1,7) = ℓ(1,8).
- Nothing links m and l1: every slot that both could reach, (1, z >= 9), has C = 0.
- The profile entries F(3,4,9) = 1 and F(1,4,6) = 1 exclude the point ∞ = [0:1] (γδ-path in I'). Every other profile entry is then automatic.
- Write m = [1:μ] and l1 = [1:ν]. The label-preserving automorphisms of kQ_c are the torus together with β -> bβ + tγδ. They act on (μ, ν) by the same affine map μ -> (gμ + t)/b, which is 2-transitive on A^1.
- So there are two orbits: μ ≠ ν (the truth, μ = 1, ν = 0) and μ = ν. The case μ = ν is realised by adding αγδw, so that C(1,9) = 0.

Iso invariant: whether ker(Hom(1,3)·-) = ker(-·Hom(6,9)) inside Hom(3,6). A label-preserving iso scales the 1-dim spaces Hom(1,3) and Hom(6,9), so it preserves both kernels. Q_c at a4 has no nontrivial automorphism (`theorist_aut.out`), so up to an inner automorphism every algebra isomorphism is label-preserving, and the invariant applies to all of them. The truth has <β> ≠ <β + γδ>; the second orbit has them equal.

**Orbit completeness.** Cartan, irr, profile and the iso verdict are invariant under automorphisms of kQ_c. So, given the classification, one value per orbit is a complete check. The table covers every orbit; same-orbit extras test the orbit computation only. "No other two-path slot" matches the referee's independent parallel-path census.

**Weakest step:** the hand classification of the orbits (the action of the automorphism group on the lines).

| row | values | Cartan | profile | verdict |
|---|---|---|---|---|
| b5 | λ = 1 (truth), 2, -3, 1/2 | = | = | ISO (4/4) |
| b5 | λ = 0, ∞ (degenerate) | = | NO | NO:groebner |
| b5 | lines 1 and 2 (mismatched) | NO | NO | NO:cartan |
| a5 | λ = 1, 2, -1/3 | = | = | ISO (3/3) |
| a5 | λ = 0, ∞ / mismatched | = / NO | NO / NO | NO:groebner / NO:cartan |
| a4 | (μ,ν) = (1,0) truth, (2,0), (1,5), (-1,3), (0,1) | = | = | ISO (5/5) |
| a4 | **μ = ν = 1, 0 (monomial), 3** | **=** | **=** | **NO:groebner (3/3)** |
| a4 | μ = ∞ or ν = ∞ | = | NO | NO:groebner |

The true own-engine End(T) is associative at all three rows, with Cartan and profile equal to the child's.

## Reproduction

```
timeout 10m .venv/bin/python -W ignore workshop/rounds/149/theorist_rigid.py    # 2.3 s -> theorist_rigid.out
timeout 10m .venv/bin/python -W ignore workshop/rounds/149/theorist_si.py       # 1.3 s -> theorist_si.out
timeout 10m .venv/bin/python -W ignore workshop/rounds/149/theorist_dump.py     # 1.4 s -> theorist_dump.out
timeout 10m .venv/bin/python -W ignore workshop/rounds/149/theorist_aut.py      # <1 s -> theorist_aut.out
mkdir -p /tmp/keller && curl -sSL https://arxiv.org/e-print/math/0601185v5 | gunzip > /tmp/keller/k.tex
timeout 10m .venv/bin/python -I workshop/rounds/149/theorist_keller.py /tmp/keller/k.tex   # -> theorist_keller.out
```

## Prior record

- E-369 / E-359 already say the library is not exposed to S_i != 0. Step 1 is that remark made exact (rediscovery-level). New here: Step 3 needs only J, and S_i is used only by Step 5.
- E-360 / E-369 matched Fosse 3.1 and 4.3, re-matched here.
- E-369 marked L4 (Rickard via Keller 3.12) UNVERIFIED. **Now matched** (l. 1047), except the D^b form.
- E-371 left b5, a4, a5 open. b5 and a5 are closed here; a4 is new: the first truth-NO on a real step's data that only the Groebner step decides. E-371's real-step NO:groebner plants were all profile-NO.

## Code changed

None in `quivermutation/`. New: `workshop/rounds/149/theorist_rigid.py`, `theorist_si.py`, `theorist_dump.py`, `theorist_aut.py`, `theorist_keller.py` (+ `.out`). No tests run, because no library file was touched.

## Next

- toolsmith or scholar: Step 4 as a proof, i.e. match `procedure.mutateAtVertex` to Fosse Steps 1-7 line by line, plus "reduction preserves the isoclass". It is the one non-citation gap in H-023.
- scholar: Rickard 1989 Thm 6.4 for the D^b form; referee Fosse Lemma 5.7.
- toolsmith: in the proposed "schurian and H_2 = 0" certificate column, do NOT extend it to non-schurian slots. a4 shows that Cartan + profile do not decide there. Instead add the kernel-coincidence invariant to the column.
- chair: E-371 can be written at "13 of 14 rigid; a4 has exactly one extra isoclass, caught by Groebner".
