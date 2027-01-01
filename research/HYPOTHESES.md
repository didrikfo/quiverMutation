# Hypotheses

Things suspected but not established, newest first, each with what would settle
it. Status is one of `OPEN`, `SUPPORTED`, `CONFIRMED → F-nnn`, `REFUTED → R-nnn`,
`PARKED`. See [`README.md`](README.md).

---

## H-034 — Residue of H-023: outside its stated scope (R steps, parents with an oriented cycle, non-minimal relations, depth >= 5 samples), the library child of a gate-admitted J = 0 step is End(T)^op
*2026-12-22* · *workshop cycle 004 planning* · **SUPPORTED, closable at conference 172** *(E-427, round 170: R steps = Theorem S for the opposite algebra, D(i) cyclic refused by the library, the 17 `reduce` raises are all at gate-refused steps; Lemma N' accepted; over Q, relative to the code reading of E-404; split from H-023)*

**Claim:** at every gate-admitted J = 0 step that is an R step, or whose parent has an oriented cycle or non-minimal relations, `reduce(mutateAtVertex)` is isomorphic to End(T)^op for the tilting complex T of Lemma H, and the equivalence holds in D^b(mod) (not only per). Inside H-023's scope the same sentence for 'other' children is a reading question (do E-382's lemmas with E-386 cover them without the classification?), settled by one reading slot in phase 1; if they do, 'other' leaves this entry. F1, F2 (E-381) are citation debts, not part of the claim (discharged in the literature by E-406). **Round 161 (E-404):** 'other' children, depth >= 5, non-minimal relations and cyclic parents with D(i) acyclic are covered over Q by Theorem S (relative to a code reading; step 7 is false over F_2); what remains is R steps (op-duality only), D(i) cyclic parents, and whether `reduce` can raise at a gate-admitted cyclic parent (17 of 618 raised). **Falsifiable:** one such step with a child not isomorphic to End(T)^op, or with a changed derived invariant (Cartan form, Phi, Hochschild data). Cyclic children: E-389 (60 steps, Lemma-H certificate YES) is the only data so far.

---

## H-033 — F-058's two nu-orbit families: for non-hypersurface Fuchsian type <2,a,b], the nu-periodic indecomposables form exactly two families up to shift, with (p, r) a formula in (a, b)
*2026-11-29* · **OPEN** *(round 169: E-422 hypothesis of Theorem N over Q and every field; E-423 step (H) proved at the N_15's, two steps open at the N_14's; round 167: E-419 Theorem N, bounded orbit at full periods, step (H) open; round 165: E-413 NO-power, E-414 Hom dims and direction lemma, E-415 Theorem T; round 164: F-061 records E-410 at nine LNAs; round 163, E-410: bounded offset proved at the six by a finite certificate, E-375 increments and orbit count open; E-411 replicates E-408's K0 test; round 158, E-399: upper half conditional-proved at CI types given (G), non-CI open; E-400: rate form = Serre dimensions (EL 6.3); round 157, E-397: D = S_w by K0 arithmetic at N_16(7), only D vs line reading S' open; round 155, E-393: Lemma O proves Euler/Hom orthogonality of the two families and non-return of non-family uniserials at 7 algebras, end law's upper half open; E-391: S_pc false at N_16(7), S_w = D by identity; E-375: no O-only/mixed uniserial returns to k = 2 p0, end-rate law, D vs slope reading unseparated; E-374: (W) sub-steps sourced; E-370: (D)'s return set holds on every separating case, its first-return r-rule fails at N_17(6); E-362: "one orbit per family" fails at N_14(5), N_15(8) but two shift families stand; E-364: N_16(8) cannot test it, no periodic object with nonzero K0 class; E-364 gives the CI formula tau^{d_i} ~ [2] given (W))* · *workshop cycle 003 planning, maverick*

**Claim:** for an LNA whose singularity category is of Fuchsian type <2,a,b] that is not a hypersurface (LMR 2112.15587 Thm 6.3(3)), the nu-periodic indecomposables of D^b (not only uniserials) form exactly two nu-orbit families up to shift, with (p, r) given by a formula in (a, b) to be written before N_16(8) is run. **Round 142 (E-362, E-364):** N_16(8) is not a CI and has no periodic object with nonzero K0 class, so it is not a test; "one orbit per family" is dropped (3 + 1 orbits at N_14(5)); the test case becomes N_14(5)/N_15(8) non-uniserial objects. **Falsifiable (original):** N_16(8) misses the pre-registered (p, r), shows one or three families, or a non-uniserial periodic object lies in a third family; N_15(7) should give one family. Bears on H-025 / F-058's open point "why two families". Speculation level: idea (two-family count tested on small cases).

---

## H-032 — Inside a Coxeter key group, walk-connected iff Phi-equivariantly Z-congruent Cartan forms (n <= 12; converse of H-024; proposed cycle 2 planning)
*2026-11-07* · **OPEN, E-420 (round 167): twisted products/rotation have no power beyond E-409; narrowed at rounds 124, 125, 129: the 'walk-connected' side fails for key-guarded walks with a J != 0 step, F/R (E-318, E-323, R-017) and pure F at n = 11 (E-332); no F-only crossing at n = 12 depth 5 (E-331); with refusal on, 0 cross joins to depth 7 on the 14-class (E-376) or n <= 10 (E-321); written up as F-057 at round 132** *(first case: the singular n = 12 key group of 47, split 14 + 33 by SNF(S), E-314; n = 9 F-010 group split 18 + 18 by q_S, E-306)* · *workshop cycle 002 planning, maverick*

**Claim:** for LNAs of length n <= 12, two LNAs in one Coxeter key group are joined by a key-guarded walk exactly when their Cartan forms are Phi-equivariantly Z-congruent. H-024 is the "only if" direction for derived equivalence; this adds completeness of the Cartan level inside a key group. **Falsifiable:** a guarded walk that joins two congruence classes (then H-015 or H-024 is false, or a census has a bug), or one congruence class that holds two walk components no deeper walk joins. Bears on H-015 (the 47-group is a second NO-capable instrument for T10) and on the R-candidate "a key group is one derived class". Speculation level: idea.

---

**2026-11-16 (workshop round 129, E-332):** the library's F-only walk (right mutations, gate, key guard) crosses at n = 11: dual(303305000) -> 403033030, one key-kept J != 0 step, SNF(S) (1,2,4) -> (1,2,2); `refuseNonTilting=True` removes it. Status line updated; E-323 (4) 'every crossing needs an R move' does not generalise.

**2026-11-08 (workshop round 121, E-317):** first case: the group of 47 has 9 census orbits (6 + 3), none mixed; each SNF class is not one orbit under known moves. Balls to depth 5 hold only J = 0 steps, so no walk-level test yet. Status unchanged.

## H-031 — Loop cancellation for pivot-reducible degree-1 loops (proposed round 118; broader than the proved models M1, M2, M4, M5)
*2026-11-05* · **RETIRED as moot for the library (round 158, E-400: no library call can meet its hypothesis; the dg-model statement itself undecided)** *(proved for 13 formal dg models under (LF)+(H1)+(H3), E-319, E-290, E-294, E-309; published non-completed source E-320; not Hom/End(T); (LF) proved for Construction-2.2 parents under (C), (H1) is (H1w), E-322; (H3) per instance only)* · *workshop round 118, theorist*

For a Construction-2.2 parent with a degree-1 loop f at i whose differential is d f = sum_p a_p r_p (a_p arrows out of i, r_p paths from t(a_p) to i, one r_p ending in an arrow b with the star letter b-bar linear in d theta_{f,a_p}), a triangular change of generators brings kM to B * T(E) with B of Lemma A shape (X1 = {w}, one Theta per pair), so kM -> N is a quasi-isomorphism. The existence of the substitution is part of the hypothesis: M5 needed a second, product-pivot step. **Falsifiable:** a loop model of this form (any number of out-arrows, paths r_p of any length, d^2 = 0) with H(I) != 0 in some cell (E-284 engine, `workshop/rounds/106/theorist_loopfilt.py`), or one where no triangular substitution reaches the shape. Bears on H-023 only through the formal step; the Hom/End(T) step is not addressed.

---

**2026-11-08 (workshop round 121, E-315):** no published splitting lemma covers it (KY 0906.0761 Lemma 2.10, DWZ 0704.0649 Thm 4.6: complete, Ginzburg / loop-free, direct sum); they supply the mechanism for the substitution and trivial-part steps, not the statement. Status unchanged.

## H-030 — The repo's gate over-admits on minimal presentations with a length-3 relation (E-080 kind); the non-minimal-presentation part is retracted (proposed round 118, narrowed round 119)
*2026-11-06* · **SUPPORTED, closed round 137: the 8 over-admissions are exactly J_i != 0 with no path in J_i, and the injectivity test equals the Hom criterion on acyclic quivers with one-source/one-target relations (E-351)** *(8 anomalies in 936 minimal-presentation parents, n = 5, 6, coefficients +-1: E-312; the redundant-relation claim retracted: R-016; all 8 refused by the injectivity test, E-327)* · *workshop round 118, skeptic; narrowed round 119, toolsmith*

**Claim now:** for non-monomial parents with a minimal presentation containing a length-3 relation, the gate can admit a vertex that Hom-verified tilting refuses (8 of 936 parents; seeds 871, 514, 1629, 1806, 1944, 2257, 2794, 3277). Redundant relations are handled correctly once coefficients are passed as rationals (E-312, R-016). **Falsifiable:** a gate-admitted vertex of a minimal presentation that Hom refuses is the claim; a proof that the gate is exact on length-3 relations (or a counterexample to the 8) refutes it. Open: which of the 8 have exactly the E-080 shape, and whether an injectivity test of p -> p(arrow) on the span closes them.

---

## H-029 — The first-step (arrows, relations) delta of an H-020 class-B floating rule is a function of the rule alone (proposed round 118)
*2026-11-05* · **SUPPORTED, RETIRED at the round-140 closing conference (no width >= 10 cases exist to test; cycle 2 backlog)** *(per rule: widths 5-7 at lengths <= w+3 and widths 8-9 at lengths <= w+4, 106 of 106 rules, E-335; registered cross-width falsifier passes without power; no proof of locality; E-310)* · *workshop round 118, skeptic*

For a class-B floating rule d (notLNA at step 1) at widths 5-6, lengths <= 8, the first mutation changes (arrows, relations) by (1,1) or (1,2), a number fixed by d alone, but not by len(added) - 1 (E-286) and by none of 15 hand-made 1-2-feature predictors beyond the best of 400 label shuffles (0.872 vs shuffled max 0.872; 19 of 400). **Falsifiable:** build the rule table at widths <= 7 and predict the delta at widths 8-9, lengths 9-10 (about 10 min per width); one wrong prediction refutes the 'function of the rule' reading at that width. This is the sharpened form of E-286's H3/H4.

---

## H-027 — A_n is reached from B_n by a tilting mutation outside the E-187 moves
*2026-11-02* · **CONFIRMED -> F-056** *(at n = 5-7: every step of the shortest paths is an irreducible silting mutation, E-328; E-287 depth 3 (n = 5), 4 (n = 6); general n open, generation UNVERIFIED; one-step vertex-local NO, E-282; round 104 ledger, E-285)*

A_n and B_n are derived equivalent for every n >= 5 (Fosse 2305.06642 Cor. 4.6, LaTeX read, E-280) but A_n is not in the E-187 move-orbit of B_n for n = 6..17 (E-247, E-280). **Claim:** some tilting mutation not among the E-187 moves (a J != 0 silting-and-tilting step, or an APR-type step the moves omit) joins B_n to A_n, so the orbit n 2^(n-5) is a move-orbit and not the class. **Falsifiable:** an exhaustive search at n = 5 or 6, with a tilting test independent of the move set (Hom(T, T[k]) = 0 for k != 0), finds no such step. **Would settle it:** the step, or the exhaustive negative; the n >= 18 closure (moves invertible and mirror-closed) is not re-proved. Open until round 105+.

---

## H-026 — The vertex-deletion K-threshold of a lone-3 key class is the shorter free stretch beside the 3: K0 = min(h, n - 4 - h) (central class: (n - 1)/2 - 2)
*2026-10-30, restated 2026-11-04* · **SUPPORTED, thread CLOSED at conference 156** *(restated: odd n, h >= 1, key level only; E-394: even-n failure explained by Fosse Thm 4.2, h = 0 breaks at n = 12; E-373: K0 = h at n = 17, h = 1..6; odd n only: the even-n extension is refuted at the self-mirror central class, E-307; key level, lone-3 classes, head and tail ends tested directly; central class n = 11..21, off-centre n = 13, 15, 17, 19: E-296, E-299, E-301, E-304 (ten fits); E-349: key changes only through K = 0 on five more classes; the original central-only wording was falsified by E-301, R-015; not class level, not derived)*

At key level, deleting an end vertex from a long free stretch next to a lone 3 stabilises (one image key) once the kept stretch has K >= K0. Central class: K0 = 3, 4, 5, 6, 7, 8 at n = 11, 13, 15, 17, 19, 21 (E-146, E-263, E-296, E-299, E-301); off-centre classes (h free vertices on the short side) have K0 = h on all 7 classes with a split at n = 13, 15, 17 (a fit to seven points, E-301); h = 0, 1 at n = 13 show no split at K >= 2. E-263's "messy" (4,7) class was a writer artefact (R-015). **Falsifiable:** a lone-3 class with K0 != min(h, n - 4 - h), (the runs n = 19 h = 5, 6 and n = 15 h = 3, predicted 5, 6, 3, held: E-304). Class level, non-lone classes and a derivation remain open. Thread S-1.

---

## H-025 — Phi periodic does not imply fractionally Calabi-Yau for LNAs
*2026-10-30* · **CONFIRMED -> F-058 (round 136, scoped: n = 10-15 groups of E-346)** *(E-346: finite exact two-shift certificate at n = 14-15 and three n = 10-11 groups; E-347: second independent nu implementation agrees; E-339: proof-level instance at n = 15 via Fuchsian R(2,3,10), referee-checked, unpublished argument; E-245, E-246, E-253: rank growth of nu^k P in several groups, verdict constant on every group swept at n = 10, 11, 12; not stated in the literature, E-251; workshop cycle 001 planning)*

For a Nakayama algebra of finite global dimension, a periodic Coxeter transformation Phi does not force Phi^m = shift. **Falsifiable:** one swept group whose nu^k P stays bounded for every k although Phi is periodic gives the counter-direction. **Would settle it:** a published statement of either direction (phase 1), or a proof that the rank growth is exact for a whole family.

---

## H-024 — Derived equivalent LNAs have Phi-equivariantly Z-congruent Cartan forms
*2026-10-30* · **SUPPORTED, scoped finding F-055 (round 124)** *(E-372: the 223 plant is 2- and 3-adically equivalent, its NO is an eigenlattice class-number effect; necessity step sourced: Ladkani math/0610685 Cor. 3.13, Lemma 3.14, E-272, E-274; E-269 YES on 3 literature pairs; E-275 supplies mixed-digit pairs, E-276 shows the bound is closed-form; E-281: E-269 YES on the 6 mixed pairs and on 11 low-lam within-quipu pairs; E-292: NO on 19 of 19 q_S-separated pairs, lam >= 1.661; NO at lam < 1.5 untested; E-366: q_S plants 22 of 22 NO at 4 more n = 11 groups, no in-class NO in 57 groups, no NO uses Nikulin)*

If A and B are derived equivalent, there is P in GL_n(Z) with P^T C_B P = C_A (or the symmetrised C + C^T) and P Phi_A = Phi_B P. Every Cartan-level NO of the workshop (the 9 NO answers of E-265 and E-269, via q_S and the Phi-commutant search) uses this as its necessity step; E-269's bound is a floating-point majorant. **Falsifiable:** one certified-equivalent pair (the 1 002 same-name n = 9 pairs of E-238, the 6 n = 12 within-quipu pairs) on which the E-269 test finds no P. **Would settle it:** a theorem number matched in the source or a proof from the Grothendieck-group isometry induced by a derived equivalence, plus the power control above.

---

## H-023 — Every gate-admitted J = 0 mutation step is a derived equivalence
*2026-10-30* · *workshop cycle 004 planning* · **SUPPORTED** *(cycle 4 planning, `workshop/cycles/004/plan.md`: SUPPORTED at its stated scope -- gate-admitted F steps, default gate, J = 0, acyclic parents with minimal relations; evidence E-377, E-382, E-386, F-059, F-060; conditional on F1, F2 (E-381, UNVERIFIED); not proved; residue = H-034; round 157, E-395/E-396/F-060: J = 0 and certificate YES at all 236 304 depth-4 steps n = 10, 11, non-author iso at 37 steps; round 155, E-392: certificate YES on 236 292 depth-4 steps and E-390's 12 hits; round 154: E-389 Lemma-H-only certificate YES on 152 409 steps incl. 60 cyclic, E-390 held-out plants exist at depth 4 only; round 153, E-386: finite-dimensionality through i* and `reduce` iso proved for acyclic minimal parents, residue = 'other' children as a class and D^b form; E-387: no wrong ideal in 2 295 sampled 'other' children; conference 152: exact missing step = Step 4, the library's child equals Fosse's printed rule at every gate-admitted step, including cyclic children (finite-dimensionality through i*) and the 19 210 unclassified 'other' children, plus the D^b form of Keller 3.12 (F1, F2 UNVERIFIED); n = 11 scope written as F-059; no step refuted; workshop cycle 001 planning; the premise of T5 and under H-015; E-383/E-384/E-385 (round 151): non-author End(T)-table rebuild 16/16, L-b..L-d machine-checked, depth-3 balls n = 7-9 clean; E-380/E-381/E-382 (round 150): non-author cohom() rebuild 16/16, Keller 3.12 matched (D^b form implied modulo F1-F3), Step 4 = reading of `procedure.py` + hand lemmas; E-377: chain reduces to one missing step (library child = Fosse's rule) plus two matched citations; E-378: at a4 one other orbit exists and Groebner rejects it; E-371: no dimension-preserving Groebner-only plant exists at 11 of 14 steps; E-368: End(T)^op iso survives the `Own` engine at the 14 steps; E-369: chain L1-L5 (rounds/145/scholar_h023chain.md), Fosse's hypothesis is J + S_i = 0; E-365: child ~ End(T)^op as algebras at the 14 J = 0 steps of E-357, n = 11; E-360: Fosse 2112.08129v2 Thm 3.1 states it for the printed rule, residual = library code computes that rule; E-348: E-345's test passes 341 planted wrong children; E-345: child = End(T) at 587 of 587 decided J = 0 steps, n <= 6 acyclic; E-329: loop-at-i admission vacuous, 12 136 cyclic-parent steps pass; E-284: loop case cancels in ten hand-sized models, computation only; M1 proved E-290, M2 proved E-294)*

If the gate admits a step with J = 0 (acyclic D(i), no loops of degree >= 1 at i, omega-reduced), the mutated algebra is derived equivalent to its parent. Proved so far: cancellation (E-235), Lemma A directly (E-240), step-7 kernel = Oppermann's for acyclic D(i) (E-199), F/R convention (E-252, E-258); the library refuses cyclic D(i) (E-211, E-222); a loop of degree >= 1 at i forces i onto a cycle, so library steps never meet one (E-279). **Falsifiable:** a gate-admitted J = 0 step whose child has a different derived invariant (Cartan form, Phi, Hochschild data). **Open joints:** E-235 step 4 against Lemma A's hypotheses after omega-reduction (E-256), loops of degree >= 1 at i (Oppermann's theorem allows them, needs a unitriangular cancellation, E-273). Join searches cannot test it (E-250, E-255, E-268). If it holds, H-015 reduces to J != 0 steps.

---

## H-022 — The walks pass through a small set of shapes, and the ones two classes share are merges
*2026-09-24, written before the first census* · **SUPPORTED** *(checks 2–4 held at every length; check 1's "no short side of three" clause refuted, its "commonest and majority short side is two" dominance clause held; one new merge -- E-054, F-054. The hub half, "a small number of shapes carries most of the walks", was not measured: no share of walks through the top shapes was computed, and the densest hubs at `n = 8` and 9 are single-class, reached from one class only, which if anything cuts against the hub idea)*

Three non-line families have mattered so far -- quipus with relations (F-034),
the squares with a side of two (F-027), one parallel pair (H-016) -- and each
was found by reading one walk by hand. The **shape atlas** (`batch.py atlas`,
`atlas.py`; spec `docs/superpowers/specs/2026-09-24-shape-atlas-design.md`)
records every quiver the depth-4 walks reach out of every LNA of `n = 8` and
`9`, and out of the `n = 10` leftovers with 20 of each quipu class, keyed up to
relabelling at four levels (L0 graph, L1 quiver, L2 relation skeleton, L3
algebra).

**The hypothesis.** A small number of shapes carries most of the walks between
lines -- hubs -- and a shape reached from two classes is a merge the label-exact
meeting of `search.meetingPoints` cannot see, because it compares quivers with
their labels.

**What must come out first, or the instrument is wrong** (`atlas.py --validate`):

1. Among the non-line L2 shapes that lead back to a line, the commonest with a
   square has a short side of **two**, and no square has a short side of three
   (F-027).
2. At `n = 9`, at least seven of the nine leftover LNAs reach `P^(6)_(1,1)`
   with relations (H-014).
3. On every quipu with monomial relations, equal L3 keys and equal
   `quipuRelations.certificate` coincide exactly.
4. Everything the label-exact search reaches at depth 2 is in the census.

A failure of 1 or 2 means nothing else the atlas says is read. A failure of 3
or 4 is a bug in the keys.

**What would settle it.** Yes: a replayed candidate merge between two orbits
that no move and no label-exact search has joined -- at `n = 10`, between two
of H-013's leftover orbits. No: every shape shared across classes is shared
only by classes already known to be one, at depth 4 and at depth 5, which says
the non-line shapes are a detour at these lengths and not a shortcut. Either is
worth having.

**2026-09-26, amended: the census ran, and clause 1 as written is refuted.**
The first `n = 8` validation failed check 1's literal wording -- "no square
has a short side of three" -- with 36 of 993 returning squares at a short
side of 3. They are genuine squares (e.g. `405000` by `[3, 2]` and `250000`
by `[-7, -8]` both reach a 3x4 square that leads on to other lines), not a
counting error: F-027 had only counted the intermediates of rule-table rules,
and check 1 over-generalised from that narrower set to "none at all". The
clause is **refuted**; the check was relaxed to "the commonest returning
square has a short side of two, and two is the majority short side", which
held at `n = 8`, 9 and 10 (3x*k* squares are 4% of returning squares at
`n = 8` and 9, 3% at `n = 10`). Checks 2 through 4 held as written at every
length. One replayed candidate merge came out of the `n = 10` leftovers --
E-054, F-054. The statement's reason for why such merges were unseen ("the
label-exact meeting of `search.meetingPoints`") is not what hid this one:
E-032's `merges.py` does not meet walks, and walks one direction only; F-054
has the mechanism.

---

## H-021 — A core's slide is a palindrome when its class is self-dual, and the head/tail difference is the reflection's shortfall
*2026-09-23* · **OPEN** *(round 048 ledger: the literal "exactly when" fails under both readings of the mirror clause (rounds 001-002 census, E-055..E-062); only the pairing `s = n - k(c)` on cores that pair survives (T1, dormant: E-061..E-064, E-067))*

**Ledger, workshop round 048 (history moved out of the status line).** Previous status line, verbatim: round 018: E-093 -- at n = 12..17, 6..18 four-letter words split across the `444` orbit with one placement in it; `3334`, `2455` outside it; round 017: E-090 -- `3334`, `2455` are one double mutation from `35` (lemma R), so they lie in the `333@1` class and not in the `444` orbit; round 014: E-085 -- the n = 17 `5046`/`5056` orbit sizes now have a saved output, and 4-letter words with a 4 add members to the one `444` orbit at n = 12..15; round 013: E-082 -- explicit offset-2 move sequences join the two orbits of E-079's lists A/B, `4@0 -> 3@1` is one table rule, `5046`/`5056` have two orbits of different sizes at n = 17, no invariant separating the parity classes; E-081 -- counted by orbit, E-077's letter-4 contrast is one orbit per n (the `444` orbit), which holds both `34`-words and 4-no-`34` words; round 011: E-079 -- lists A, B are the words alternating between two single-relation orbits (`3@2`/`5@0` even n, `3@3`/`6@0` odd n), a fit with two misses at odd n, not a proof; round 010: E-076 -- the key-coarser lists at n = 14..16 are the n = 12/13 lists by parity, and `348`/`349` at 16 are the `4056` orbit and its mirror; E-077 -- of `aaa` only `444` merges at n = 12..15, but words with a 4 merge generally, so the `34` route is not singled out; round 009: E-072 -- the equal-size singleton pairs of `344 348 349` (15..17) and `4046` (14..16) are one orbit plus its mirror, and the key-coarser cores at 12, 13 are not the 7 of E-061; E-073 -- the `aax` drift closes for a = 3, 5, 6, 7 and not for `44x`, by a computed criterion; round 007: E-069 shows 39 of the n = 13 fits are vacuous and most informative ones chance-level, while the interior centre formula and the n = 15, 16 fits of the E-062 cores survive a null; E-070: `34x` pairs as `o <-> hi - o`; eight cores pair their offsets by a reflection at `n = 13` and 14, `3346` does not -- E-052, F-053); round 001: under the literal reading the "exactly when" fails, since 129 of 139 cores hold a mirror and 20 hold one with no reflection (`3346` holds its own mirror), and round 002 ran the strict reading too: it fails as well (108 pairing cores hold no strict mirror; 7 cores hold one without a reflection), so no reading of the mirror clause gives an "exactly when"; at n = 16 offsets `{1,2}` of `4056` are two mirror-image orbits; round 003: the 7 mirror-without-reflection cores pair at every even n 12..18 and fail at 13, 15, 17, so that defect is an odd-n effect for them, and for cores whose outside block is interior the overhang is the H-020 tail minus head (13/13 at n = 13) -- E-055, E-056, E-058, E-060, E-061, E-062); round 004: the 12 cores of E-062 keep `k`, `d` at n = 15, 16 and pair at 15, three lose the fit at 16 (so parity is not the story for them), and `k(33x) = 2x` -- E-063, E-064; round 006: orbit-plus-mirror classes refine the key classes in all 139 cores at n = 10, 12..16, and the 20300 pairs at n = 16 are one orbit and its mirror (E-066); `k(33x) = 2x` follows from a drift of the double mutation plus the seed `333`, lower bound derived, not extended to `44x` (E-067). The conjecture below is kept as stated; its "exactly when" is refuted as worded, and a restatement is wanted only with a rule for k(c) that predicts a held-out core (maverick, round 047).

**The conjecture.** For a single-cluster core `c` there is a centre `s(c)` with
`s(c) = n - k(c)` such that, under the reduced walk, `c@o` and `c@(s(c) - o)`
are always in one orbit, **exactly when** the orbit of some placement of `c`
holds the mirror of a placement of `c`. Then the slide of `c` read on offsets
`0 .. s(c)` is a palindrome, and the offsets beyond `s(c)` -- one for `45`,
where `s = n - 8` and the last offset is `n - 7` -- are what make the head and
the tail of H-020 differ.

**Why it is worth asking.** H-020 says the head and the tail are two numbers per
core; this would make them one number and a shift, and would say which cores
can have a head that differs from their tail by more than the shift. It would
also halve every census of such a core at no risk: half its offsets are the
other half's reflections, which the shared walk already exploits when an orbit
closes and now, since E-051, when one caps.

**What would settle it.** For every single-cluster core of `--max-word 4` at
`n = 14`: walk each offset under the reduced walk to closure (a few seconds
each since E-051), record which offsets and which mirrors each orbit holds, and
check the two sides of "exactly when". `3346` is the known case without a
pairing and should have no orbit holding a mirror of its own placements; a core
with a mirror in its orbit and no reflection pairing refutes it.

**What it would not explain.** Cores with a different centre for their inside
and outside offsets, and the two-cluster words, where each cluster has its own
distance to its own end (H-020's third amendment).

**2026-09-24: the censuses cannot test it** (E-053). Every mixed slide from 13
to 18 is `i^h o^m i^t` with `|h - t| <= 2`, so every one is a palindrome after
stripping at most two insides from one end, which H-020 already implies. The
conjecture is about which offsets share an orbit, and no ledger records that;
the run it needs is still the `orbitReport` sweep above.

---

## H-020 — Where a core may sit is fixed by its distance to the two ends, not by the length
*2026-09-20* · **SUPPORTED** *(for a single heavy cluster, 283 cores at `n = 13` to 17 without an exception under the plain walk -- E-046; under the reduced walk 1186 of 1192 comparisons from 13 to 18, the six failures all words whose slide at 13 is one or two offsets -- E-051; `45` closed at every offset to `n = 17` -- E-052; every length 13 to 18 complete, 12064 of 12064 comparisons, and the pair words too -- E-053; two clusters did not obey it under the plain walk -- E-047)*

**The conjecture.** For an overlapping core placed alone in a line, whether the
moves carry it to an almost separate LNA depends only on how far it sits from
the source and how far from the sink. There are two numbers `head(c)` and
`tail(c)`, belonging to the core and not to the length, such that the core at
offset `k` in a line of `n` is placeable exactly when `k < head(c)` or the core
ends within `tail(c)` of the sink, and is outside everywhere between.

**Where it comes from.** F-042 found one instance of this by hand: the `45` core
is placed against the source or within one arrow of the sink and nowhere else,
at every length from 9 to 13, and the law is invisible at `n = 9` where all
three offsets are inside. E-045's census is the first run to ask it of many
cores at once. Of the 62 cores it completed at both `n = 13` and `n = 15`, the
25 that have an `outside` anywhere all read as `i…i o…o i…i` with the head and
the tail **the same at both lengths** and the outside middle taking up both
extra offsets. Not one has an inside in its interior.

**Why that is not yet a finding.** It is two lengths, and the shorter of the two
is the one F-042 already covered, so `n = 15` is carrying the claim alone. Both
censuses stopped a third of the way through their catalogue and both stopped at
the same place in it, so the 62 cores are the *front* of the catalogue — short
words, small overlaps — and not a sample of it. Six placements at `n = 15` are
undecided, and five of them sit exactly on a head or tail boundary, which is
precisely where a wrong `head` or `tail` would come from. And `outside` is a
statement about this move set, not about derived equivalence.

**What would settle it.** The same census at a run of lengths, complete rather
than truncated, which E-045's 486x now makes a night's work rather than a
month's:

```
python overnight.py --hours 9   --run "batch.py cores 12 --max-word 4 --jobs 4"   --run "batch.py cores 14 --max-word 4 --jobs 5"   --run "batch.py cores 16 --max-word 4 --jobs 5"
python batch.py cores 14 --max-word 4 --summary
```

The summary prints `head` and `tail` per core. The hypothesis says those two
columns are identical at every length; a single core whose head or tail moves
with `n` refutes it as stated, and a single core with an inside in its interior
refutes the shape. Resolving the six undecideds is worth doing first, since they
sit where the answer changes:

```
python batch.py cores 15 --max-word 4 --join-limit 40000   --cores 245,2045,2245,2555,2556,3344 --jobs 6
```

**What it would mean if it held.** Placeability would be a boundary condition
and nothing else — the interior of a long line would be uniform, and the whole
question would reduce to two finite numbers per core. It would also say what is
*not* happening: no interaction between the core and the length, and nothing
that appears only at some particular `n`. H-018 asks the same question the other
way round, in terms of overlap rather than placement.

**2026-09-22: asked at a run of lengths, and it holds for one cluster** (E-046).
The censuses at `n = 11, 12, 14, 16` are complete and `13, 15, 17` are partial.
Every single-cluster core decided at two lengths from 13 to 17 was compared
between them: **975 comparisons over 283 cores, no failure**. `45` is head 1,
tail 2 at every length from 11 to 17 and `504` head 2, tail 1. The six
undecideds this entry said to resolve first are all outside at three times the
limit, with the heads and tails unchanged. Three amendments to the statement:

* **The ends are words, not counts.** `4056` is `oio`, `oooio`, `oooooio` at
  12, 14, 16: inside one offset from the sink and outside at the sink itself.
  Its suffix `io` does not move with `n`, which is the conjecture's substance,
  but "inside exactly when `k < head(c)` or within `tail(c)` of the sink" is too
  narrow a way to say it. The statement that survives: *there are two fixed words
  `P(c)` and `S(c)` and a verdict `v(c)` such that the slide at every long
  enough `n` is `P(c) v(c)^m S(c)`.* Every mixed single-cluster slide seen has
  `v(c) = o`; none is inside in the interior and outside at an end.
* **"Long enough" is about 13.** Twelve single-cluster cores change shape
  between 11 and 12 or 12 and 14, all of them words long enough that their
  slide at the shorter length is three offsets or fewer and every placement
  is near both ends.
* **One cluster only.** Pair words break it 31 times, as they must: each of
  two clusters has its own distance to its own end, and the one far from the
  sink drifts further away as the line grows (`3500035`: `iio` at 14, `ooooo`
  at 16). What two clusters obey is H-018's question, answered in part by E-047.

**2026-09-22: the census above was measured with a one-way free move** (F-052,
E-049). Walked with the relation added as well as deleted, 60 placements at
`n = 11` and 12 move from outside to inside. `45` and `504` do not move, but
`4056` becomes `oii` at 12 (outside at the source, inside in the interior),
which is the shape the amended statement says is never seen, and `404`, `405`,
`5004` lose their outside bands altogether at those lengths. Twelve is below
the "long enough" of the second amendment, so this refutes nothing yet, but the
975 comparisons are comparisons of the plain walk and the law has to be asked
again of the reduced one, at 13 and above, before it is read as a property of
the moves:

```
python batch.py cores 13 --max-word 4 --walk reduced --jobs 4
python batch.py cores 14 --max-word 4 --walk reduced --jobs 4
```

F-051 is the mechanism, seen from the orbits: the outside interior of `45` at
`n = 14` is one closed orbit, containing offsets 1 and 5, so it can only have
one verdict.

**What would settle it now.** A proof, not more lengths: the moves carry a
cluster through the interior of the line (F-051), so the claim is that the rule
table acts the same way on every interior position, and only the anchored and
edge moves see the ends. The two partial lengths are worth finishing for the
record -- `cores 13` and `cores 15` at `--max-word 4` are a few core-hours each
-- and `n = 18` is the length at which a counterexample would first have room
beyond anything checked.

**2026-09-23: asked again under the reduced walk** (E-051, E-052). The shared
censuses at `n = 13` and 14 are complete, and 15 to 18 are partial. No
single-cluster slide at 13 or 14 is inside in its interior. Every pair of
complete slides from 13 to 18 was compared: 1186 of 1192 hold, and the six that
do not are at `n = 13`, for words of six or seven letters whose slide there has
one or two offsets -- the "long enough" of the second amendment is better read
as *three offsets or more* than as a length. `45` walked to closure at every
offset from 12 to 17 is `i o^(n-9) i i`, head 1, tail 2, as under the plain walk.
F-053 gives a mechanism for part of it: the outside band of `45` is one closed
orbit per **reflected pair** of offsets, so the slide is a palindrome up to one
offset at the sink; H-021 asks whether that is the general shape.

**What would settle it now.** The census at 15 to 18 under the reduced walk,
finished, which E-051's faster walk and larger cap make a night's work.

**2026-09-24: 13 to 18 complete, no exception** (E-053). Every shared census
of `--max-word 4` from 13 to 18 closed every placement, and so did the
five-letter words at 13 to 15, the six-letter words at 14 and the eight-arrow
relations at 17. Over every pair of lengths, where the shorter slide has three
offsets or more: **12064 of 12064** single-cluster comparisons hold, and
**1544 of 1544** two-cluster ones -- the third amendment's drift was the plain
walk's `35`/`36`. No slide at any length holds an inside in its interior. Head
and tail are each at most 2 and never both 2. `n = 19` is the next length with
room for something new, at a larger cap (E-053: the biggest outside orbit at
18 is 430492 rows).

---

## H-019 — The leftovers do not thin out with the length, and past `n = 12` they are most of it
*2026-09-19* · **SUPPORTED**

**The conjecture.** The fraction of LNAs that neither the quipu theorem names nor
the moves carry to one it names does not tend to 0 with the length. It rises,
and the classification's present machinery covers a share of `A_n` that goes to
nothing.

**Why it is worth stating as a hypothesis rather than assuming either way.**
Every complete answer the repo has is at a length where **every vertex is within
three arrows of an end** — `n = 8` is the last length classified without a
search — and the anchored rules are exactly the ones an end is in reach of. So
the short lengths are not a small version of the long ones, they are the case
where the mechanism that does the work is always available. Nothing measured so
far distinguishes "the leftovers are a boundary effect that thins out" from "the
leftovers are the generic case and the short lengths are the exception".

**What is already known, exhaustively** (F-032, by coverage rather than by
sampling): the moves with no rule table leave 0.6% of `n = 9`, 5.4% of `n = 10`
and 16% of `n = 11` unplaced. So the series so far is 0.6, 5.4, 16, 28 — rising,
and rising faster than linearly in the first three steps.

**What a first sample says** (E-044). `batch.py sample`, uniform over all the
LNAs of the length: **28% +- 5.8 leftovers at `n = 12`**, from 60 draws. The
sampler is calibrated where the answer is known — 400 draws at `n = 10` give
4.8% +- 1.1 against the exhaustive 5.4%, and an exhaustive pass at `n = 9` gives
0.70% — so the `n = 12` figure is a measurement and not a guess. Preliminary
nonetheless: 60 draws, one seed. The orbit walk is forward only and capped, so a
row it fails to place may still be placeable and every rate here is an **upper**
bound on the true leftover fraction.

**What would settle it.** Samples of a few thousand at `n = 12, 14, 16, 18, 20`,
which is what the `sample` task exists to run and what a machine can be left
doing:

```
python batch.py sample 16 --count 4000 --jobs 7 --budget-hours 9
python batch.py sample 16 --summary
```

The rate is the first thing to read off. The second, and the reason each
leftover is recorded with its overlap profile and relation count, is **whether
long leftovers take shapes the short lengths have no room for** — a
configuration needing, say, six clear arrows on both sides cannot exist below
`n = 14` at all, and if the shapes at `n = 16` are the `n = 11` ones scaled up
then the mechanism is understood and only the coverage is missing. If they are
not, there is something new to find, and H-018's "pushed to an end" is the
reading to test it against.

**What would refute it.** A rate that levels off or falls between `n = 14` and
`n = 20`. That is a real possibility and not a formality: the moves get more
room to act as the quiver lengthens, and the double mutation of F-032 in
particular carries every relation crossing the one it slides.

**2026-09-20: `n = 15` is set up and not yet run**, with a mutation search out
of every leftover, which no sampling run has done before -- `--depth` was added
with the task and E-044 used depth 0:

```
python batch.py sample 15 --count 6000 --depth 4 --jobs 7
python batch.py sample 15 --count 6000 --depth 4 --summary
```

A pilot of 12 draws timed while setting it up came out 1 by the theorem, 6 by
the moves, **5 leftover**, which is the right order for the series 0.7, 5.4, 16,
28 to be continuing but is 12 draws and means nothing on its own. The costs, for
whoever sizes the next one: a draw is about 52 s of one core, ranging 0 to 150,
and a depth-4 deduplicated search out of a leftover is 27 to 65 s.

The search records `reached`, `hereditary` and the walk's dedup ratio per
leftover. That is H-017's census -- relations against cords over what each
leftover reaches -- asked at a length where F-040's caveat about single clusters
near an end may not hold.

**2026-09-20: 879 of the 6000 draws are in, and the number they give is not yet
comparable with the series above** (E-045). The raw split is 7.7% theorem, 34.2%
moves, **58.0% +- 1.7 leftover**. Before that is read against 0.7, 5.4, 16, 28,
two things have to be settled, and neither is a matter of drawing more:

* **One leftover in six was the cap and not the moves.** 81 of the 510 had
  walks that hit the 20000-row limit rather than closing, so the figure is an
  upper bound with a known and sizeable slack in it, and the slack grows with
  the length -- which is exactly the direction that would manufacture a rising
  series out of a flat one. `probe` now records `orbitClosed` and the summary
  splits the two. The number to compare with the exhaustive figures is the
  closed one; the way to shrink the gap is a larger `--orbit-limit`, which is
  now in the ledger's name so the two runs cannot be mixed.
* **The earlier points in the series were measured a different way.** 0.6, 5.4
  and 16 are F-032's exhaustive coverage counts, and 28 is 60 sampled draws at
  `n = 12`. A clean series wants the same instrument at every length, which is
  cheap now that the walk stops early: `--depth 0` is about a millisecond a draw
  below `n = 13`, so `n = 12, 13, 14` can be re-measured by sampling in minutes
  and compared with the exhaustive answers they already have.

The cost note above is superseded. A draw at `n = 15` with `--depth 4` cost 257
s of one core over the 879, which is five times the depth-0 pilot estimate --
the depth-4 search runs on every leftover, and leftovers are most of the draws
at this length. Depth 0 and depth 4 are worth running as two different jobs at
two different counts rather than one.

**2026-09-22: `n = 13` and `n = 17` by the same instrument** (E-048). `n = 13`,
4575 draws at depth 0: **39.9% +- 0.7 leftover, every one of them a closed
orbit**, so no cap in the number at all. The series by one definition is 0.7,
5.4, 16, 28, 39.9 -- still rising, by about twelve points a length. `n = 17`, 214
draws: 47.2% +- 3.4 leftover with a closed orbit and 22.4% more whose walk hit
the cap; E-045's `n = 15` rows split the same way give 48.8% closed and 9.2%
capped.

So the rise is established through `n = 13` and **not above it**. The closed
fraction, a lower bound, is flat from 15 to 17; the capped fraction, which could
land on either side, more than doubles. "Most of it past `n = 12`" is true of the
upper bound from `n = 15` and not yet of the lower one anywhere. The one run that
separates the readings is the same draws at a larger walk:

```
python batch.py sample 15 --count 20000 --orbit-limit 100000 --jobs 4
python batch.py sample 15 --count 20000 --orbit-limit 100000 --summary
```

and the same at `n = 17` if `n = 15`'s capped rows turn out to close. A depth-0
draw is 14 s at `n = 13` and 152 s at `n = 17`, not the millisecond the entry
above guessed -- the closing walk is the whole cost.

**2026-09-23: the capped share at `n = 15` was all outside** (E-051). The same
draws at `--orbit-limit 100000`, 1444 of them: **57.4% +- 1.3** leftover, and
every leftover orbit closed -- the largest at 60852 rows. E-045's 48.8% closed
plus 9.2% capped was 58.0%, so the cap was hiding no placements at all. The
series by one instrument, closed orbits only, is now 0.7, 5.4, 16, 28, 39.9, --,
**57.4** at `n = 11` to 15: still rising, and "most of it past `n = 12`" holds
from 15. `n = 17` (1131 draws at 20000) is 49.6% closed and 22.9% capped; if
its capped draws close as `n = 15`'s did, it is 72.5%. Read as the fraction the
moves *place*, 84, 72, 60, 43 and perhaps 27 percent from 11 to 17: a fall of
about a sixth per unit of length, steady enough to be worth fitting once `n = 17`
is clean.

**What would settle it now.** `sample 17` at `--orbit-limit 500000`, which
E-051's faster walk makes a few seconds a draw; and the same at 15 under
`--walk shared`, since every number in this series is the plain walk's and the
reduced walk places more (E-049).

**2026-09-24: both run** (E-053). `sample 17` at 500000, 3030 draws: **72.2%
+- 0.8**, every leftover orbit closed, and every draw capped at 20000 is a
closed leftover -- the capped share was all outside, as at 15. `sample 15`
under the shared walk, 20000 draws: 56.9% +- 0.4; on the draws both ledgers
hold, the reduced walk rescues 9 of 829 plain leftovers. The series by one
instrument is 16, 28, 39.9, 57.4, 72.2 at 11, 12, 13, 15, 17, and what the
moves place falls by a factor of about 0.82 per unit of length. The leftover
share rises at every fixed overlap from 15 to 17, not only overall. What is
left: `n = 19`, and a shared sample at every length for a series by the
stronger walk, which costs a tenth of a second a draw at 15.

---

## H-018 — What escapes the quipu theorem is a placement, not an overlap
*2026-09-18* · **OPEN**

*Renumbered at merge from `H-016`, which was taken on `main` first by an unrelated entry while this branch was open. Session logs and commit messages from the branch use the old identifier.*

F-042 measured that no bound on the overlap separates the LNAs the quipu theorem
and the move table place from the ones they do not: the smallest step past
"almost separate" -- one pair of relations sharing two arrows -- already contains
outsiders at every length from 9 up. What the same measurement suggests instead:

**The conjecture.** An LNA is carried to an almost separate one by the moves iff
every one of its heavy clusters can be **pushed to an end**. The evidence is that
the cores with room -- `0^a 4 5 0^b` and its opposite `0^a 5 0 4 0^b` -- are
outside exactly when `a >= 1` and `b >= 2`, that is, exactly when neither end is
within reach, while `33`, `44`, `34`, `43`, `54`, `55` and `333` are inside at
every placement because each of those *can* be pushed out.

**What is odd about it, and is the part to explain.** `55` overlaps in four arrows
and is always inside; `45` overlaps in three and is not. Whatever "can be pushed
to an end" means precisely, it is not monotone in the overlap, and the only
structural handle so far is that the two escaping cores are opposite algebras of
each other.

**What would settle it.** A census of every core at `n = 14` and `n = 15` -- if a
third family appears, this phrasing is already too narrow. A move-by-move account
of why `55` clears and `45` does not; whichever move does the clearing should say
what the obstruction is. And the sharper version: whether the escapees are outside
the *classification* or only outside this move set, which the quiver-level search
can answer where `orbitOf` cannot.

**Why it matters more than the pattern asked for.** If placement is the
coordinate, then a generalisation of the quipu theorem cannot be a condition on
the relation profile alone, and the short quivers could never have shown this --
at `n = 9` every placement of the `45` core is inside. F-042, E-037.

**2026-09-20: the census this asks for now has a command, and has not been run.**
`batch.py cores` slides every heavily overlapping core word along a line at every
offset, which is F-042's hand slide as a resumable job. Written against this
entry and against F-040's count of separated clusters:

```
python overnight.py --hours 9 --only sample15 cores15 cores13
python batch.py cores 15 --max-word 4 --summary
python batch.py cores 13 --max-word 4 --summary
```

Three things about it are worth stating before the answer is in, so that they
are not read into the answer afterwards.

* **`n = 13` is run as a control, and is the more important half.** A census at
  one length is a list of rows; the law in F-042 is what *changes* between
  lengths, and the table there is five rows for one core. The two runs give the
  same table for every core at two lengths.
* **A verdict of "outside" here means the forward move orbit closed**, which is
  a statement about this move set and not about derived equivalence -- the same
  caveat `orbitOf` has always carried. A placement whose orbit hit its cap comes
  back `undecided` and not `outside`, which is the E-037 lesson built into the
  instrument: 49 barricades were once recorded as failures by a walk that had
  run out of rows, and `movesJoin` joined them in 45 seconds.
* **What would already be new.** F-040 found no LNA outside a quipu class with
  two heavy clusters separated by a free arrow, at any length it could count,
  and said the shape barely fits below `n = 12`. The summary counts exactly
  those rows. Either they are all placed, which extends F-040's count to a
  length with room, or one is not, and then the single-cluster reading that
  every finding since F-040 rests on is too narrow.

The instrument is checked against F-042's published slide at lengths 9 to 12 and
against the mirrored `504` slide, in `tests/test_cores_task.py`.

**2026-09-20: it was run, it was cut off a third of the way through both
lengths, and none of the three things above got an answer** (E-045). What came
back is 62 cores at both lengths, from the front of the catalogue -- short words
and small overlaps -- which is the part of it F-042 had already looked at. In
particular the count this entry says would already be new got **no units at
all**: the two-cluster words are appended to the catalogue after every single
core, and neither length reached them. They need a run of their own, and
`--max-word 2 --pair-word 2` is it.

The partial table does say one thing, and H-020 is that thing written down
separately rather than folded in here, since it is a different shape of claim:
the head and the tail of every slide that has an outside in it are the same at
`n = 13` as at `n = 15`. This entry asks *which* configurations escape; H-020
asks where an escaping one may sit.

**2026-09-22: the two-cluster shapes, run at `n = 14` to 17, and the count
this entry said would already be new** (E-047). Of 434 rows with two heavy
clusters and a free arrow between them, **32 are outside** -- so the shape is
not all placed, and the first outsider is at `n = 14`: `330004500000`. But
looking each half up alone at the same offset of the same length:

* **no outside pair has two placeable halves** -- 364 pairs whose halves are
  each inside alone are all inside, and all 32 outsiders have a half that is
  outside alone (in `330004500000` it is the `45`, sitting in its own outside
  band);
* **the halves are not independent**: 24 pairs are inside although one half is
  outside alone -- a `33`, `34` or `44` at the source end, three or four arrows
  before a `35` or `36`, carries the pair in;
* **without a free arrow it goes the other way too**: eight pairs touching
  through a one-arrow overlap (`35 0^g xx` at offset 1) are outside with both
  halves inside alone.

For the conjecture as stated, "every heavy cluster can be pushed to an end":
the direction "some cluster cannot, so the LNA is outside" fails if "cannot" is
read as "cannot on its own" -- the 24 are counterexamples to that reading. The
other direction survives everything run. The single-cluster reading that the
findings since F-040 rest on survives in the weaker form: at these lengths a
separated two-cluster LNA is outside only where one of its clusters would be.

What E-047 could not ask: whether the rescue survives a wider gap (it reaches
three offsets at gap 3 and two at gap 4, at `n = 17`), and anything about
`--pair-word 3`, whose run spent its catalogue cut on gap-1 pairs that can never
have a free arrow. Both want `--gaps 5,6`.

**2026-09-23: the rescues were the plain walk's** (E-051). With a free arrow
between the clusters (gaps 5 and 6 at `n = 17`, complete, plain walk) two
placeable halves made a placeable pair 330 times in 330. The 62 pairs rescued
from an outside half all had a `35` or a `36` as that half, and the reduced walk
places `35` and `36` at every offset from 13 to 18. Under the shared walk at 17
and 18 (partial) no half is rescued: every pair that is not inside has a half
that is outside or undecided alone. So far the two-cluster verdict is the worse
of its halves' and nothing else, which is the answer this hypothesis predicts
for clusters that are genuinely apart.

**2026-09-24: complete at 17 and 18, and three-vertex halves at 16** (E-053).
5948 separated pairs, every one decided: a pair is inside exactly when both
halves are inside alone, **5948 of 5948**, with no rescue anywhere --
including the 4407 pairs of `--pair-word 3` at `n = 16`, the first run whose
three-vertex halves are genuinely apart.

---

## H-017 — A quipu in the class always carries more relations than it has cords
*2026-09-17* · **OPEN** *(round 115, E-303: the key shifts the defect distribution weakly but is not separable from the source LNA; round 105, E-283: defect not constant per key class at n = 9 depth 5; round 069, E-203: a defect-1 positive control passes, 5 of 5 members; round 061, E-185: a cord-bearing tree-quipu positive control passes at n = 9, L = 5 and 6; the E-089/E-094 "no MONO control" concerns cycle members; round 018, E-094: all 2376 n = 8 cord members (six LNAs, length <= 5) carry a sum relation, no monomial member at n = 4, 5, 8, still no positive MONO control at n = 8; depth shallower than E-089's; round 017, E-091: no monomial cord member at n = 8, L = 6 for six walked LNAs, no positive MONO control; round 015, E-089: n = 8 controls with cords (sum relations) are found at depth 6 and not 5, at the size of the n = 9 negatives; no monomial cord member found at n = 6, 7; round 014, E-084: an n = 8 control with relation-bearing sources finds its source in every run at its depth and none one step short, at 7e3-4e4 nodes, but its members have no cords; round 013, E-083: the n = 9 depth-6 negatives are full walks of about 5e4-6e4 nodes and an n = 7 depth-6 control finds its target 16 of 16, but the control members are cheap ones and no n = 9 member is known; round 011, E-078: all 16 K = 4 candidates at n = 9 reach nothing at depth 6; round 010, E-075: `toolsmith_verify.py` shards the search (`--cand`, `--budget-hours`); a second K = 1 candidate reaches nothing at depth 6 (434 s); round 009, E-074: the search passes an L = 5 control at n = 6 and the four K = 1 candidates at n = 9 reach nothing at depth 5; round 007, E-071: the search finds a class iff a member lies within its depth, so the depth-4 negative for the 16 below-diagonal candidates is weak; round 004: not refuted at n = 9 to depth 6; the Coxeter polynomial and the Euler form do not predict (cords, relations), the form only bounds relations below by 1 or 2 -- E-065)*

*Renumbered at merge from `H-015`, which was taken on `main` first by an unrelated entry while this branch was open. Session logs and commit messages from the branch use the old identifier.*

F-034 says every LNA outside a quipu class reaches a quipu quiver *with*
relations. The question this asks is what those quipus look like, because a
theorem in the shape of `thm:QuipuToAn` needs a normal form and not a census.

**The observation.** Walking every LNA outside a quipu class at `n = 9` to depth
5 and grouping what it reaches by (cords, relations):

| LNA | excess overlap | (cords, relations) reached |
|---|---|---|
| `3033030` | 1 | (1,3) (1,4) (1,5) (2,4) (2,5) (2,6) (3,5) |
| `3345000` | 4 | (1,2) (1,3) (1,4) (1,5) (2,3) (2,4) (2,5) (2,6) (3,5) |
| `3505000` | 3 | (1,2) (1,3) (1,4) (1,5) (2,3) (2,4) (2,5) (2,6) (3,4) (3,5) |
| `4444400` | 8 | (1,3) (1,4) (1,5) (2,4) (2,5) (2,6) |

and so on for the rest. Over all nine LNAs and every member reached, **the number
of relations exceeds the number of cords, every time**: the pairs seen are
(1,2) (1,3) (1,4) (1,5) (2,3) (2,4) (2,5) (2,6) (3,4) (3,5), and never (1,1),
(2,2) or anything below the diagonal.

**Why that would be the right shape.** A quipu class is exactly the case where
the relations can all be turned into cords, so its members include one with
relations = 0. Reading `relations - cords` as a **defect**, the theorem's case is
defect `<= 0` and everything this project cannot classify has defect `>= 1`. The
minimum over a class is a class invariant by construction; at `n = 9` it is 2 for
`3033030` and 1 for the eight-member class, so it is not merely "not zero" -- it
separates the two classes the theorem misses.

**A sharp prediction, and the reason to care.** The polynomial enumeration of
F-034 offers candidates *below* the diagonal -- `3033030`'s polynomial is carried
by `P^(1,1,1)_(1,0,1,1)` with three cords and a **single** relation. If the
observation is a law, that candidate is not in the class and the polynomial match
is a coincidence. That is a falsifiable statement about a specific algebra, and
settling it either finds the normal form or kills the pattern.

**What would settle it.** Deeper walks -- depth 6 and 7 at `n = 9`, where the
depth-5 counts have stopped moving for most rows -- and the same census at
`n = 10` and `n = 11`. A member below the diagonal refutes it outright. A proof
would want an invariant that counts relations against cords; the Euler form is
the obvious place to look, since for a tree quiver of global dimension 2 the
number of relations is read off it, and what breaks that here is exactly the
higher `Ext` the overlapping relations create.

**The caveat that applies to all of this.** F-040: at these lengths every LNA
outside a quipu class is a *single* overlapping cluster, usually against an end.
A normal form fitted to those may say nothing about a quiver long enough to hold
two clusters far from both ends.


**Conference 136 (round 136):** H-017b's key form is closed without a run (E-342: the registered test has no power at E-303 scale and a full n = 11 census costs ~130 CPU-h with a relation-length confound); H-017 itself stays OPEN on min defect >= 1.

**Amendment (round 119, E-314; idea, not run).** Proposed sub-statement H-017b: at n = 10, 11 the depth-5 defect of monomial quipu members depends on the Coxeter key beyond the source LNA's own features. Test: per-LNA mean defect, between-key variance after regressing out LNA features, key labels permuted among LNAs; about 15 LNAs per n; minimum detectable effect delta* fixed first by a planted-defect control; a non-significant result reads "not detected at power 0.8 for delta >= delta*", never "key irrelevant". Full text: `workshop/rounds/119/maverick.md`, last section. An OVERNIGHT proposal, not run.
---

## H-016 — Walking through a parallel-arrow quiver reaches a merge nothing else does
*2026-09-18* · **OPEN** *(no gain at n ≤ 7 to depth 6, which is where a gain could not show anyway — E-035; at n = 9 one member of nine reaches the region at all, and it reaches nothing new nine mutations into it — E-036)*

The procedure produces quivers with parallel arrows and, since F-039, the engine
can state them, the gate admits them and the Coxeter key over them is right. So
there is a region of the mutation graph that no search has ever entered. **Is
anything in it?**

The reason to think so is the shape of the one walk looked at by hand. From
`3030` at `n = 6` by `[1, 3, 4, 1, 4]` the quiver has two arrows `1 -> 6` and a
commutativity relation between the two parallel paths `5 -> 1 -> 6`; mutating at
3 comes back out to a quiver with **no** parallel pair carrying
`5 -> 1 -> 3 -> 6 = 5 -> 1 -> 6`. That quiver was unreachable at any depth
before. Whether such an exit ever lands on a *line* — which is what a merge
needs — is the question.

**What is measured.** Nothing gained at `n = 6` or `n = 7` to depth 6: the same
LNAs are reached with the gate allowing parallel arrows and with it refusing
them, from every LNA and every relation dual, not one start gaining or losing a
line (E-035).

**That is a weak negative and should not be read as an answer**, for two reasons
that are both about where it was measured.

* **Depth.** Entering the region and returning costs mutations. The one exit
  known takes six to reach a parallel-free quiver and that quiver is not a line,
  so a depth-6 comparison cannot see a return to a line at all. The test needs
  depth 8 or more, which is why it was not run here.
* **Length.** `n <= 7` is covered 100% by the move rules with no search at all
  (F-021). There is nothing at those lengths for a search to find, whatever it
  walks through. The lengths where a search still has to place rows are `n >= 9`,
  and `n = 10`, `n = 11` are where H-013's leftover orbits sit.

**What would settle it.** Run the comparison at `n = 9` or `n = 10` and depth 8,
against the orbits `merges.py` leaves as singletons — the same targets as H-013.
A single LNA pair joined only through a parallel-arrow node settles it yes; a
clean negative at that depth and length is worth having either way, because it
would say the region is a detour rather than a shortcut and the classification
need never enter it.

**Do not run it at `n <= 8` again.** E-035 is that run and it found nothing, for
reasons that are about the sizes and not about the region.

**2026-09-18, amended: the test is much cheaper than it looked, and the first
part of it is done.** `search.DeeperWhen` gives the extra depth only to the
branches that reach the region, so the comparison does not cost a whole extra
level of search. At `n = 9` it costs 2% of the run at depth 4 and 4% at depth 5,
because **exactly one of the nine leftover members reaches a parallel-arrow
quiver at all** -- `3033030`, whose walk fires 600 times at depth 5 where the
other eight fire never (E-036). Nothing is gained at either depth.

That narrows the hypothesis rather than answering it. `3033030` is alone in its
orbit and alone in its Coxeter polynomial group, so the guard forbids it reaching
any other leftover: the only outcome visible from it is reaching a **seeded** LNA,
which would say a leftover is in a quipu class after all. And because it is the
only member that enters the region, the depth-8 run this hypothesis asks for is a
run of *one* member, not of nine -- which is what makes it affordable. `n = 10`
and `n = 11` have not been looked at this way and are where the leftover orbits
are that H-013 cares about.

**That run has since been made, and it is a negative.** `3033030` from itself and
its dual at depth 7 with two extra mutations for the region: 29122 firings, 826
grants, the condition still holding **nine** mutations in, and the only LNA
reached is its own relation dual -- which depth 5 already reached. Twenty minutes
on one core. Depth 6 + 2 is the same answer (E-036).

So the `n = 9` half is done, past the depth this hypothesis asked for, and the
region is a detour there. What it does **not** do is settle the hypothesis:
`3033030` is alone in its Coxeter polynomial group, so the only outcome it could
ever have shown is a leftover turning out to be in a quipu class, and one member
at one length is not the claim. **What is left is `n = 10` and `n = 11`**, where
H-013's leftover orbits sit several to a polynomial group and a merge between two
of them is a thing the search can actually find. Find which of their members
reach the region first -- if it is again a handful, the run is again cheap.

---

## H-015 — The Coxeter guard is sufficient, not merely necessary
*2026-09-18* · **REFUTED in the step reading → R-017 (round 122: n = 11 key-kept J != 0 step changes SNF(S), E-318); class reading for F-only walks: crossing at n = 11, F-057** *(round 122: E-318 -- round 045 ledger: the key guard is not a tilting test -- key-keeping steps fail `tiltingPlus` at n = 7 c1, c2 (E-147, E-151) -- but whether those children are derived equivalent is untested; no recorded n <= 8 merge was found to use one (E-150); under the J = 0 premise all 25 failing n = 7 children are joined to an LNA (E-157, E-160, E-163); round 065: step-7 kernel = Oppermann's for acyclic parents, cyclic case open (E-193); no J != 0 key-kept edge in the n = 8 edges deep enough to test (E-192); round 066: the uniform transpose is the repo's Cartan indexing (E-195), Oppermann Sect. 7-8 read for hypotheses (E-196); round 067: printed-path parents acyclic (E-198), g = gd and Lemma L without acyclicity, D(i) criterion (E-199); round 111: 89 of 89 n = 7 class-1 key-kept J != 0 steps are Cartan-congruent, so the Cartan test cannot separate them, E-295)*

**Ledger, workshop round 045 (history moved out of the status line).** Previous status SUPPORTED, resting on: E-034 (cospectral quipus not linked, depth 5-6); E-080 (step-7 shape fails `tiltingPlus` already at n = 5, hand-built); E-086 (guarded walks from LNAs reach gate-admitted non-tilting parents at n = 6..9, the guard refuses every one, 0 of ~1.3e6 guard-admitted steps fail `tiltingPlus` -- but each walk stopped at its first rejecting level, distance 5-7, before the E-087 rewrite fix); E-087 (E-086's loose end at n = 8 is the `reduceAgainstPivots` defect); E-095 (Cartan congruence agrees with `tiltingPlus` on all gate-admitted steps, n = 5..7); E-096 (n = 8 c2 depth-8 guarded walk, 0 key-moved steps). Against it: E-139 (E-136's meeting path is not a tilting path); E-140, E-142 (class 0: every J != 0 step leaves the key); E-147 (n = 7 c1, c2: J != 0 steps that keep the key, fail `tiltingPlus`, Cartan incongruent under the step's own map); E-151 (16 of 80 978 and 9 of 79 143 key-keeping steps fail `tiltingPlus`, first at parent depth 7-8). In its sufficiency reading ("an admissible mutation holding the Coxeter key is a tilting mutation") the hypothesis is **refuted for tilting** at n = 7 c1, c2 by E-147/E-151; no R-entry yet, because the hypothesis was about derived equivalence and the failing children have not been tested for membership in the class (Cartan incongruence under the step's own map does not decide it). What E-150 adds: the F-041 n = 8 merges and all 56 692 guarded depth <= 4 LNA-started edges at n = 6..8 (n = 8 partial) are J = 0, so no recorded merge examined is carried by a J != 0 step; deep merges (distance >= 5, E-096, pipeline depth 5-6) are not examined. To close: an independent derived-class test of the E-147 children (T10), and the deep-merge replay with per-edge `tiltingPlus`. **Round 047 (E-155, E-156):** n = 8 c2 depth-8 walk has 0 of 104 629 key-kept edges failing `tiltingPlus`, and the 10 F-041 n = 8 merge witnesses (length 3 + 3) are all J = 0; both are in the E-150 direction (no recorded merge uses a J != 0 step), not the E-151 direction; status unchanged. **Round 049 (E-157, E-158):** a tilting-only meet-in-the-middle search joins 19 of the 25 E-151/E-147 failing children (and all 25 parents) to an LNA of their class by printed J = 0 `tiltingPlus` paths (conditional on the premise that such steps are derived equivalences; 5 misses and 1 undecided are bounds, not out-of-class proofs); none of the 25 lies on a seed-to-seed walk shorter than 15 in the explored graph. So the key guard admits children that fail `tiltingPlus` yet are (given the premise) in the class: evidence for the *class* reading, not for the tilting reading; status unchanged.

**2026-09-18, first test.** The two cospectral quipus of order 9 — `3060000` and
`3004000`, different trees and one polynomial, so the guard is blind between them
— are **not linked**, at depth 5 or 6, with the guard on or off. `3060000`
reaches only its own dual; `3004000` reaches eight LNAs; the two sets are
disjoint. E-034. This is the place a guard-passing non-equivalence would show
first, and it does not show.

F-038 fixed the search by requiring that every step keep the Coxeter polynomial.
That is a *necessary* condition for a derived equivalence, and the whole repo now
leans on it as though it were sufficient: a path the guarded search finds is
taken as proof that two algebras are in one class (F-037 is exactly such a
proof, and every merge of E-032 rests on it).

**The suspicion is that within this setting it is sufficient** — that an
admissible mutation which holds the Coxeter polynomial fixed really is a tilting
mutation here, so the guarded search proves what it claims.

**Why it is not obvious, and might well be false.** The polynomial is not a
complete invariant, and F-010 says precisely where it fails: cospectral quipus,
the first pair at order 9. If two algebras can be cospectral without being
derived equivalent, then in principle a single mutation could step between them,
hold the key, and pass the guard. Nothing rules that out. The guard removes the
600-odd failures per `n = 7` search tree that F-038 measured; it does not prove
there are none left.

**Evidence for, such as it is.** The condition is the same one R-005 imposed on
rule verification, and under it 16 of 67 candidate rules survived and none has
since been found false. Every one of the five links of E-032 was replayed
step by step under it, and independently each pair is already known to share a
polynomial by a different route. And the guard changes no answer at `n = 6` or
`n = 7` — the corrupt region it removes never contributed a line at those sizes —
so it is not doing violence to results that were right.

**What would settle it.** A second invariant applied along a guarded path:
`τ`-periodicity data, Hochschild cohomology, or the Avella-Alaminos–Geiß *[Round 055, E-172: Hochschild cohomology is dead as an LNA invariant: HH^* = k for every LNA (theorem, 2312.14699 / 0805.1018 Prop 5.1); brute force n <= 10 agrees.]*
invariant where it applies (R-008 says it does not apply directly here). Cheaper
and worth doing first: take every step the guard admits at `n = 6` and `n = 7`,
and check whether the two algebras have the same *hereditary form* where both
reach one — F-036 makes that a mutation invariant, and it is independent of the
polynomial. A step passing the guard and changing the hereditary form would
refute this outright.

**Why it matters.** If it is false, then the guard is an improvement and not a
fix, and every positive claim the search makes — F-037, the merges of E-032,
F-034's walks — needs a second invariant before it can be believed. If it is
true, the search is sound and can be trusted at depth, which is where the
remaining classification questions live.

---

## H-014 — Every class outside the quipu theorem has a quipu-with-relations member, and one of them is canonical
*2026-09-17* · **SUPPORTED**

F-034 establishes two things at `n = 9`, `n = 10` and `n = 11`: every Coxeter
polynomial carried by an LNA in no quipu class is also carried by quipu algebras
with relations, and at `n = 9` and `n = 10` a mutation walk proves that every
such LNA really does reach one, within three mutations. The hypothesis is the
general statement, in two parts.

**Part 1, the existence.** Every derived equivalence class of LNAs contains an
algebra whose quiver is a quipu — with relations where the theorem's quipus have
none. The quipu theorem is then the case where the relations can be cleared away
entirely.

**Part 2, the normal form, which is what would make it a theorem.**
`thm:QuipuToAn` is useful because it is a *bijection*: one quipu per class, named
by parameters read off the LNA. What F-034 has is the opposite — 1746 quipu
algebras on one class at `n = 9`, over 16 of the order's 18 quipu shapes. A
theorem in the shape of the quipu theorem needs a canonical one, and the
hypothesis is that some rule (fewest relations? shortest total relation length? a
particular orientation?) picks it out, and that its parameters are a function of
the LNA the way `k` and `m` are.

**Part 2 has a shape already, at `n = 9`.** `python families.py members 9
--depth 3` prints what the walks actually reach, and what they reach first is one
quipu over and over: **`P^(6)_(1,1)`**, the line on eight vertices with a single
pendant vertex at the second — one mutation's worth of quipu. `3033030`, whose
relations are `1-2-3-4`, `3-4-5-6`, `4-5-6-7`, `6-7-8-9`, appears there as

    1 -> 2 -> ... -> 8  with  2 -> 9,  relations  2-3-4-5, 3-4-5-6, 5-6-7-8

— the relations carried along one vertex, one of them absorbed into the branch,
and the count down by one. Seven of the nine LNAs at `n = 9` reach that same
shape, the other two reach `P^(5)_(1,2)`. Whether the correspondence is a
function of the LNA, and what it does to the relations in general, is exactly
what part 2 is asking; the material to read it off is what `members` prints.

**Part 1 is now measured, not just suspected.** Every one of the 9 LNAs outside a
quipu class at `n = 9`, every one of the 262 at `n = 10`, and every one of a
random 200 of the 2647 at `n = 11` reaches a quipu with relations **within three
mutations** — none reaches none, and the median LNA reaches 16, 20 and 27 of them
(F-034). What is open in part 1 is the rest of `n = 11` and beyond, and whether
it is a theorem rather than a run of small cases.

**Evidence for.** The counts of F-034 and the walks behind them; and the fact
that the phenomenon is old and small — `D_4` with one two-arrow relation is
`kA_4` after a single mutation (F-035), so quipu-with-relations to line is a
mechanism the procedure performs routinely rather than a coincidence of the
polynomial.

**What is in the way.** A polynomial match is necessary and not sufficient, and
at `n = 10` one of the seven polynomials -- `T^10 + T^9 + T + 1`, which
`34504030` and `50505000` carry -- is shared with a quipu class, so a match
against it says nothing at all about those two (the paper's `remark:Coxeter`
makes the same point). Those two are the `UNPLACED` rows, and they are exactly
the ones a polynomial can never settle.

**What would settle it.** For part 1: `quipuRelations.reachedQuipuAlgebras` from
every LNA outside a quipu class at `n = 11` and `n = 12` — `n = 10` is done and
takes 7 minutes, `n = 11` about an hour and a half. An LNA that reaches none at a depth where its neighbours reach
twenty is the interesting outcome and is where a counterexample would show. For part 2: take the confirmed members of one
class and look at what they have in common — the `--verify` path of
`families.py` produces them, and `classpage`-style drawing would make a family
visible faster than a table will.

**Why it matters.** It would be the first statement about the classes the quipu
theorem misses that is about *shape* rather than about search. Every tool the
project has for those classes at the moment is negative -- a certificate that an
algebra is in no quipu class -- and F-033 closes the hereditary route, so a
family with relations is what is left.

---

## H-013 — The leftover orbits sharing a polynomial are few classes, and the search can say which
*2026-09-17, written before the overnight run* · **SUPPORTED** *(2026-09-18: `n = 10` answered, two predictions right and one wrong; the search's own soundness is now the open question — E-032, E-033)*

**2026-09-26, amended:** the shape atlas found a merge between two of the four
orbits E-032 left apart in one polynomial group at `n = 10` (`30330300 ~
30330400`). E-032's `merges.py` walks one direction at a time from each
member — right mutations, or left ones via the relation dual — and collects
the lines reached; this merge needs a mixed path, `[7, -9, -10]` from
`30330300`, three guarded steps, which it could not take at any of its depths
(to 8). The atlas found it by meeting two right walks in the middle, at a
quiver that is not a line and so had to be compared up to relabelling. That
takes one more orbit off the ceiling: at most 9 non-quipu classes, so
**43–45** derived classes at `n = 10`, not 43–46 — F-054. *(Corrected before
merge, same day: the first wording blamed label-exact comparison in
`search.meetingPoints`, which `merges.py` does not use.)*

**2026-09-18, what the run returned.** `n = 10` finished all four depths. Twelve
orbits fall to **at most 10** classes, so the derived classes at `n = 10` number
between **43 and 46**, not the 43–48 written below. `n = 11` got through depth 4
and most of depth 5: 54 orbits to at most 51, so between 84 and 115. The full
table of predictions against outcomes is in E-032.

The prediction that failed is the one to keep. `34504030` and `50505000` —
the pair the Coxeter polynomial can never separate, which this hypothesis called
singletons under every move known — **are linked by a depth-7 mutation path, from
both sides**. If that path is real, the invariant that could not separate them
did not need to: they are one class. The "what would settle it" line below said a
real separation needs an invariant beyond the polynomial; what this shows is that
the pair needing one may simply not exist.

**What the alarm clause got wrong.** It said an ALARM "would refute F-032's
orbits". Two fired, and they refute nothing about the orbits: each of the two
orbits involved carries exactly one Coxeter polynomial across all of its members.
The alarm is about the **search**, which is a possibility this hypothesis did not
consider at all. E-033.

**Still open.** A negative remains a depth bound rather than a separation, and
nothing here changes that.

The `break`-for-`continue` bug in `mutationSearchDepthFirst` (E-033) would have
made the depths weaker than they read, by abandoning the remaining vertices at a
node whenever one mutation there yields an illegal relation — but it **did not
fire once** in this run: `isIllegalRelation` prints when it triggers, and all
three logs contain zero such lines over 121 core-hours. The bug is latent here,
not active, so the depths below stand as searched.

**The original statement and predictions, unchanged:**

F-032 leaves, at `n = 10`, 12 orbits in 7 Coxeter-polynomial groups once the
orbits are closed under the relation dual (which is derived equivalence and
which neither the free move nor the double mutation performs — E-029 caught a
first search rediscovering only that). So the derived classes at `n = 10`
number between **36 + 7 = 43** and **36 + 12 = 48**. Three groups have more than
one orbit:

| polynomial | orbits (members) | certified not p.h. | prediction, before the run |
|---|---|---|---|
| `(λ-1)²(λ+1)²(λ²+1)(λ⁴+λ³+λ²+λ+1)`, `C(2,4,5)`'s | 2 (69, 42) | none | **merge**, at depth ≤ 7. Three weights have no parameters, so if both are piecewise hereditary they are the one canonical algebra |
| `(λ-1)²(λ+1)²(λ²+λ+1)(λ⁴-λ²+1)` | 4 (all tiny) | every member | **at least two stay apart** to the depth reached — their members barely move |
| `(λ+1)²(λ²-λ+1)(λ⁶-λ³+1)` = `T¹⁰+T⁹+T+1` | 2 (1, 1): `34504030`, `50505000` | neither, by our criteria; both, by the paper's τ-path | **no link** to depth 8 — both are singletons under every move known. Whether they are derived equivalent is open and the paper does not say |

At `n = 11`: 54 orbits in 20 groups, so between 84 and 118 derived classes.

**What would settle it.** `python merges.py 10 --depths 5 6 7 8` and
`python merges.py 11 --depths 4 5 6`. A link merges; its absence is only a depth
bound, and a real separation needs an invariant — `τ`-periodicity data or
Hochschild cohomology, not the Coxeter polynomial.

**An ALARM in either run** — a link between orbits of different polynomials —
would refute F-032's orbits, and would matter more than any merge.

---

## H-012 — Every free move is also a mutation equivalence
*2026-09-16* · **SUPPORTED** -- settled at `n = 8`, F-041

F-028 establishes that deleting a relation of two arrows keeps the *derived*
equivalence class. It says nothing about the mutation class, and the two are not
the same question. The suspicion is that they coincide here: that an LNA is
always mutation equivalent to its stripped form, so the free move is a shortcut
through the mutation graph rather than a step outside it.

**2026-09-17.** By the known mutation moves only — double mutation, edge moves
and the whole rule table — 8 of 429 LNAs at `n = 8` and 44 of 1430 at `n = 9`
are not joined to their stripped form (E-029). That is a gap in the known moves,
not a counterexample; the test this hypothesis asks for still needs the
mutation classes, i.e. a finished classification with its search paths.

**Evidence for.** Against an end it is a single mutation: E-027 found
`(l, …, 2) → (l)` by one left mutation at the sink, for every `l` it tried, and
F-029's collapse is the same thing with a spectator. And a two-arrow relation
alone in its window slides any distance (F-020's lone slide), so one that can
reach an end can be deleted there.

**Evidence against, or at least in the way.** Sliding needs room. The table
already shows a two-arrow relation that can be slid to the sink and still not
deleted there — `(3,0,0,0,2,0)` in `A_8` reaches `(3,0,0,0,0,2)` and never
`(3,0,0,0,0,0)` — because the collapse rule's window is not clean. F-029 removes
that particular obstruction, but only for a companion starting on the window's
last arrow. Whether every configuration can be cleared is open.

**2026-09-17, one route tried and closed.** If both an LNA and its strip reached
a relation-free quiver with the same underlying tree, F-036 would join them by an
explicit sequence and settle the pair. They do not: of the 8 gap rows at `n = 8`
and the 44 at `n = 9`, **not one reaches a relation-free quiver at depth 4**, on
either side. The bridge has nothing to work with here. E-031.

**2026-09-17, and then a route that works.** Asked one relation at a time -- the
whole strip is a composition of single deletions -- and settled by meeting in the
middle rather than by one search reaching the other: **every single two-arrow
deletion at `n = 8` is a mutation equivalence**, 562 by the known moves and the
last 10 by a meeting at 3 + 3 mutations. So the hypothesis holds outright at
`n = 8`. At `n = 9` it holds for 1989 of 2002 deletions and at `n = 10` for 6974
of 7072; of the 13 left at `n = 9`, eleven have both sides almost separate with
the same quipu, so only two are outside the theorem's reach as well. F-041.

**2026-09-18, the barricade.** The shape the hypothesis is doubted for -- two
heavy clusters walling a two-arrow relation in, with free arrows between -- built
at the lengths where it first fits. All 95 shapes at `n = 13` to `16`, six cluster
types on each side and gaps of one to three arrows: **the moves strip the
two-arrow relation out of every one of them**. 46 by a one-way walk and the other
49 by meeting in the middle (`freeMoves.movesJoin`), those 49 having been reported
as failures by a walk that had merely run out of budget. So the barricade does not
trap the relation at the lengths where it first exists. It remains untested at the
lengths the doubt was raised for -- four clusters at 30 to 50 vertices -- where
nothing can be enumerated. E-037.

**What would settle it.** For each `n` where the mutation classes are known,
check whether every LNA and its strip share one. A single pair that does not,
with the mutation classes verified, would be the more interesting outcome: it
would be a derived equivalence that is not a mutation equivalence, which the
classification has never yet had to handle.

**Why it matters either way.** If it holds, the free move can be used anywhere
the mutation class is what is wanted, and the rule table is simply missing rows.
If it fails, then `classification` has a real distinction to maintain and
`freeMoves`' warning is not a formality.

---

## H-011 — Every class is reached by walking a heavily overlapping run to an end
*2026-09-16* · **OPEN**

F-022 gives the one mechanism known to reduce the overlap of an isolated pair:
walk it to an end of the quiver with the pair slide and collapse it there. The
suspicion is that this is not one mechanism among several but **the** mechanism
-- that the derived equivalence class of any LNA is reached from an almost
separate one by a sequence of interior moves that carry its heavily overlapping
runs to an end, and collapses there.

**2026-09-17 — the mechanism is in the literature, and the residue is no longer
a gap (F-032).** `proposition:doubleMutation` of arXiv:2310.08346 *is* this
hypothesis's walk-and-collapse, with any number of bystanders allowed: an
interior double mutation slides a relation while carrying everything crossing
it, and the same move at `t = n` is the collapse. With the free move it places
every LNA in a quipu class at `n = 9, 10, 11`; what is left is provably not a
quipu class. The end still matters — the interior half alone reaches 770 of
1430 at `n = 9` against 1421 — so the hypothesis's *shape* is confirmed. Its
literal statement ("every class is reached from an almost separate one") was
always false for the non-quipu classes, which contain no almost separate LNA;
read it as quipu classes only. The sharp question below is overtaken: the rows
left at `n = 10` are not waiting for rules (190 of 262 have both ends occupied,
and they are non-quipu classes whatever their ends look like).

**Why it is worth stating.** If it holds, the classification needs no search at
all: the seeding, the slide families and the anchored collapses generate
everything, and n = 10 and beyond become a matter of counting rather than of
mutation. If it fails, the LNA it fails on is the first evidence of a genuinely
different obstruction, which is worth more than another rule.

**Evidence for, and it is now substantial.** Coverage at n = 9 has gone from 45%
to **60%** on nothing but rules anchored to an end -- 100% at n = 6, where a
classification needs no search at all any more (F-022, F-023). Every rule that
crosses the almost separate line does so at an end; not one floating rule
reduces the overlap of an isolated pair.

**What the first end-discovery run settled.** Of the two readings this
hypothesis offered for why the runs of three were stuck, the second is right.
At n = 8, of the 155 LNAs then unplaced, **126 had a rule whose left-hand
pattern was present and which did not fire**, because further relations were
sitting in its window; only 29 had no rule with their pattern at all. The rules
were not too narrow, they were too **clean** -- and 188 of the 229 anchored
rules now listed carry a bystander they step around (F-023).

**The residue was the search bound, as predicted, and raising it paid.**
E-024's 33 unreachable LNAs at n = 9 were almost all pairs with a long relation,
which no run had ever planted. With `--max-arrows 7 --max-width 8`, discovery
against the ends verified 3045 more rules and took n = 8 to 98% and n = 9 to
84%; measured for the first time, n = 10 is 63% and n = 11 is 47% (E-025). So
the mechanical reading keeps being the right one, and the residue keeps being
about the bounds rather than about a new obstruction.

**And the first widening batch behaved exactly as the hypothesis predicts.**
`discover.py --extend` verified 625 widened rules in eight minutes: coverage went
to **100% at n = 7**, 95% at n = 8 and 73% at n = 9, and the number this
hypothesis said to watch -- LNAs for which *no* rule has the pattern at all, the
ones more widening cannot fix -- fell from 29 to **5** at n = 8 and stands at
**33** of 392 at n = 9 (E-024).

**Two moves found from outside the search have now taken n = 8 to the end of it
(E-027).** With F-028's free move and F-029's end doubling added, `A_8` needs
**no search at all**: 21 orbits and nothing left over, where the rule table alone
left 10 rows. `A_9` falls from 380 orbits and 222 rows to **77 and 37**. That is
the strongest evidence this hypothesis has had, and it came from two mechanisms
the discovery runs could not express rather than from more searching. It also
sharpens what is left, and the residue at `n = 9` turns out to have one property
in common, which is the sharpest form this hypothesis has yet taken:

**All 37 have a relation at the source *and* a relation at the sink.** Every one
of them is also already reduced, so F-028 has nothing left to give them. If the
mechanism this hypothesis names is walking a heavily overlapping run to an end
and collapsing it there, then an LNA with both ends already occupied is exactly
the case where there is no end to walk to — and that is precisely, and only,
what is left. Just 1 of the 37 is certified non-piecewise-hereditary, so the
other 36 are a gap in the rules rather than algebras outside any quipu class.

The property is an `n = 9` fact and not yet a general one: at `n = 10`, 670 of
the 887 rows left have both ends occupied and 660 are reduced, so the
characterisation is strong but not complete there. Whether it becomes complete
once `n = 10` has the rules `n = 9` has is the question to ask next, and it is
the concrete form of this hypothesis to try to break.

**Evidence against, and it is weaker than it looks.** 392 rows at n = 9 are
still not placed. The 33 with no rule at all were the candidate for a fourth
configuration, and they are not one: 32 of them contain a relation of five
arrows or more, and discovery has only ever been run at `--max-arrows 5
--max-width 6`, where such a relation cannot appear beside another. They are a
search bound, not a phenomenon.

**What would settle it.** Keep re-running the blocked-rule diagnostic after each
batch and watch that count as a *share*. While it stays small the hypothesis is
holding and the remaining work is mechanical -- another widening pass, a wider
spectator margin, two spectators instead of one. If it grows, there is a
configuration the whole approach does not reach, and the LNA it first appears on
is worth more than another hundred rules. Raise `--max-arrows` and
`--max-width` before reading anything into the current residue -- looking at it
by hand is cheap and, this time, it was the search bound.

---

## H-010 — Overlap is reducible only at an end, and that is a theorem about the procedure
*2026-09-16, strengthened the same day* · **SUPPORTED** *(E-426, round 170: at J != 0 the gate-only walk 330300 -> 020300 makes a pair block almost separate, Lemma 1 of E-412 fails there, F-062 (J = 0) stands; E-421, round 167: end discriminant, pairs at every margin; E-412, round 163: gap-2 argument for tilting mutations on three isolated pairs, not retired; E-367: 0 of 16 clean cells lower)*

F-022 is an empirical statement: no interior sequence found so far reduces the
overlap of an isolated pair. The suspicion is that it is exact -- that **no**
interior mutation sequence does, whatever its length -- and that the reason is
visible in the procedure rather than in the search.

**2026-09-17 — not contradicted by the paper, but "isolated" now carries all
the weight.** The lead said `proposition:doubleMutation` might be an interior
overlap-reducing statement. On an *isolated* pair it is not: the companion
lengthens onto `r`, drops, and `s+1 → t+1` replaces it — the pair slide, nothing
more. But with bystanders the interior move (`s > 1`, `t < n`) **does** lower
the maximum overlap of the whole LNA: 1416 of 7164 interior applications at
`n = 10`, with the relation count going down by one in 1430 (E-029). So an
interior mechanism reduces overlap when something else crosses `r`, and this
hypothesis survives only as a statement about a pair with nothing crossing it.
Coverage still depends on the ends — interior applications alone place 770 of
1430 at `n = 9` against 1421 with them — so the ends are not incidental. The deep
probe (`probe.py 1:3,2:3 --steps 7 --clearance 9`) was **not** run on 2026-09-17;
it tests the isolated case only, which the proposition does not reach.

**It now rests on better evidence than it did.** The probes F-022 quoted allowed
mutations at every vertex of A_13, so they were not testing interiority at all.
Re-run where the ends are genuinely out of reach, `(1:3) (2:3)` reaches 2, 4, 4
and 6 LNAs at three, four, five and six mutations, and not one of them has a
smaller overlap (F-024). Six is two deeper than before, and the interior orbit
turns out to be five times smaller than the earlier numbers suggested -- most of
what those probes reached, they reached with an end's help.

**And the one sequence that ever lowered it is the boundary in disguise.** With
an end in reach, six mutations take `00003300000` to `30000020000` in A_13. The
middle of that sequence walks the relation down the quiver one vertex at a time
until it is at arrow 1, and the sequence is not translation invariant: shifted
by one to four, it does not even produce an LNA. So it is not a counterexample
to this hypothesis; it is H-011's mechanism, arrived at in one sequence rather
than as a composition of rules.

**Why it should be provable rather than searched for.** The collapse at the end
uses the one thing an end has: the source of the line has no arrow into it. The
procedure's steps at a vertex are about the paths through it, and at the source
there are none coming in, so the relation ending there has nothing to be
re-formed against and is dropped. In the interior the incoming arrow puts it
back. If that argument can be made properly it is a **conserved quantity**
statement -- the overlap of an isolated run is invariant under interior
mutation -- and it says the move table is complete in a direction, which no
amount of searching can say.

**What would settle it.** Either a proof from the procedure's step 7, or a
counterexample: an interior sequence, of any length, that lowers the overlap of
an isolated pair. `python probe.py 1:3,2:3 --steps 7 --clearance 9` is the next
search, and it is expensive -- six mutations took 43 minutes. The probes already
run are in E-021 and E-025 and should not be repeated; in particular **do not
re-run them without a clearance**, which is what made the earlier ones measure
the wrong thing.

**A cheaper line than searching deeper.** F-025 found that the two ends of the
quiver behave differently for an unequal pair -- the sink shortens it, the source
does nothing. Whatever asymmetry in the procedure explains *that* is likely the
same one that explains this, and it is a question about one mutation rather than
about seven.

**Caveat.** "Isolated" is doing work. A pair with a third heavily overlapping
relation was thought not to be invariant -- `(1:3) (2:3) (3:3)` dissolves in
three mutations -- but that turns out to hold only for short runs: at three
mutations `(1:3) (2:6) (3:7)` is as frozen as a bare pair (E-025). So the
statement is not simply "runs of two are invariant and longer runs are not", and
the right form of it is still open.

---

## H-009 — The move rules are a one-dimensional cellular automaton, and its theory applies
*2026-09-14, first check 2026-09-15, parked 2026-09-16* · **PARKED**

**Parked, deliberately, in favour of H-010 and H-011.** Not because anything
below is wrong -- F-017 stands, and the caveat it answers was a real one -- but
because the reading has to be fitted to the part of the problem that is still
open, and the part that is still open has just been identified precisely
(F-021): the heavily overlapping LNAs, and among them the isolated overlapping
pair. Its own last paragraph already says the translation to an arrow row is
finite-state only under *almost separate* relations, which is the part that is
already easy. A theory of the easy part, arrived at by fitting this problem to
another domain, is the likely yield, and the cost of getting it is a literature
sweep.

The two findings since are also the wrong shape for classical CA. F-022's rule
is anchored to an end of the quiver, so the boundary is not a perturbation of
the interior rule but where the interesting behaviour lives; and the empirical
invariant of H-010 -- the overlap of an isolated run, unchanged by any interior
sequence -- is a conserved quantity that wants proving from the mutation
procedure, not recognising in a rule table.

**When to unpark.** If H-010 is proved and the proof reads as a conservation law
rather than a computation, the CA literature on additive invariants is then
looking at something known to be there, which is a different proposition from
looking for one. Start from the arrow row, as F-017 says.


An LNA of length `n` is a row of `n - 2` cells, cell `i` holding the number of
arrows in the relation starting at vertex `i + 1`. Every move rule found so far
is then literally a **local rewrite on that row**: `lnaMoves.describeLink` only
admits a rewrite whose *window* contains every relation it touches, `matchesAt`
slides that window along the row, and the rules themselves read as
neighbourhood-to-neighbourhood maps — the pair slide (F-013) translates a
two-cell pattern one place along; the other verified rules lengthen or shorten a
relation depending on what overlaps it on either side.

That is the setting of **one-dimensional cellular automata**: a finite alphabet
(relation lengths, bounded by `n`), a finite neighbourhood (the window width), a
local transition rule, and boundary behaviour at the two ends that differs from
the interior — which is exactly the phenomenon H-007 is about.

**Why it might pay.** Questions we are currently answering by brute-force search
are standard questions there, with machinery behind them:

* *which rows are reachable from which* — the orbit/reachability problem for a
  rewriting system, and the injectivity/surjectivity theory of CA maps;
* *do the rules generate everything, or are there invariant classes* — additive
  invariants and conserved quantities of a local rule, which is the CA way of
  saying "a derived invariant the moves preserve";
* *when does a family of rules parameterised by window width collapse to one
  statement* — H-008's question, and the block/rescaling constructions are built
  for it;
* *how much does the boundary matter* — the difference between a CA on `Z` and on
  a finite interval, which is well studied and is H-007's question.

The nearest formal fit is probably not classical CA (synchronous, everywhere at
once) but **asynchronous CA** or a **one-dimensional rewriting / subshift**
presentation, since a mutation applies at one place at a time. Sand-pile and
chip-firing models are the closest-looking relatives: local, order-independent
in the right circumstances, with a well-developed theory of reachability and
invariants.

**What would settle whether it is worth pursuing.** A literature sweep first —
asynchronous CA and local rewriting on finite words, reachability under a finite
set of local rewrites, conserved quantities of local rules — then one concrete
attempt: state the verified move table of `lnaMoves.VERIFIED_MOVES` as a rule set
in that language and ask whether any standard result gives the orbit structure we
are currently getting by search.

**Caveat that would sink it.** A move is only valid when every mutation in its
sequence is admissible (R-005), and admissibility is a condition on the *algebra*,
not on the row of numbers. If the admissibility side conditions cannot be written
as part of the local neighbourhood, the CA picture describes something strictly
larger than the moves and its conclusions do not transfer.

**That check is done, and it passes → F-017.** Whether a rule applies comes out
of the window's cells plus one bit -- whether a relation covers the window's
first arrow having started earlier -- over 991,064 comparisons at lengths 5 to 9
with no disagreement; and wherever a rule matches, its mutations are legal, 1218
confirmations and no failures. So the side conditions *are* local and the CA
picture is about the right object.

**What the check also settled, which was not the question asked.** The state has
to be indexed by **arrows**, not vertices. A per-vertex cell holds a relation
length, which is unbounded in `n`, so the alphabet is unbounded and a relation
reaches arbitrarily far right; a per-arrow row carrying "covered / starts /
ends" has a fixed alphabet and makes that one bit a property of the cell at the
window's edge. Any attempt at this should start from the arrow row.

**Where it will strain.** Translating a per-vertex row into a per-arrow one needs
the number of relations open at each arrow. That is bounded by two under *almost
separate* relations and unbounded otherwise -- and the heavily overlapping LNAs
are exactly the ones the classification still has to search for (H-003). So the
CA reading may be exactly a theory of the part that is already easy.

---

## H-008 — Rule families are parameterised by relation length and overlap, and some need more than three mutations
*2026-09-14, settled 2026-09-15* · **CONFIRMED → F-020**

**Confirmed in both halves.** The lone short-relation slide is one statement for
every `d`, and it needs `d` mutations -- so its members from d = 4 on are exactly
the rules a three-mutation search cannot see, however simple they are.  Verified
for d = 1 to 7, both directions, 63 confirmations each with no failures, and
generated by `lnaMoves.shortRelationSlideRules` rather than waiting for discovery
to reach them.  The pair slide (F-013) is the other half: a family whose mutation
count does *not* grow.  The note below is what was suspected.

The rules found so far are individually verified but individually unilluminating.
The suspicion is that they are members of a handful of families parameterised by
the lengths of the relations involved and the size of their overlap — the shape
the quipu result has — and that **a family can be simple to state while needing
more mutations for larger parameters**. A rule requiring four or five mutations
would be invisible to a search bounded at three, however simple its statement.

H-001 is the proof of concept: the pair slide is one statement for every relation
length, and the search only found two members of it.

**Deliberately not being pursued yet.** Generalising from a three-mutation search
risks fitting families to an artefact of the search bound rather than to the
mathematics. Deepen the search first — see H-007.

**What would settle it.** Search deeper (four or five mutations, interior
embeddings), then look for families across the enlarged table; check whether the
mutation count of a family grows with its parameters.

---

## H-007 — The rules that matter live in the interior of long quivers
*2026-09-14* · **SUPPORTED**

On a quiver of length 6 or 7 every vertex is within a step or two of an end, so
the special cases that apply near a boundary apply almost everywhere, and a rule
that is really about the interior cannot be told apart from one that depends on
an end being nearby. The interesting interaction effects — between the number of
relations, their lengths, and how much they overlap — need room to appear.

**Evidence so far.** Discovery at length 8, where a six-arrow window first has
room to sit clear of both ends, found 34 rules that lengths 6 and 7 did not.

**What would settle it.** `lnaMoves.discoverLocalMoves` plants a pattern in the
middle of a length-13 or 14 quiver and mutates only near it; comparing its yield
against whole-quiver discovery at the same sequence length measures the effect
directly.

---

## H-006 — Every class of LNAs is a quipu class, a canonical-type class, or non-piecewise-hereditary
*2026-09-13* · **SUPPORTED**

By Happel's classification a hereditary abelian category is either the module
category of a hereditary algebra or derived equivalent to a canonical algebra.
So a piecewise hereditary LNA should be derived equivalent either to a tree
algebra — a quipu, in this setting — or to a canonical algebra; and what is left
is the non-piecewise-hereditary case.

**Evidence.** Exactly true at n = 9: 18 + 1 + 1 = 20 (F-011).

**Caveat that would break it.** "Tree algebra" is not the same as "quipu algebra".
A hereditary algebra of a tree that is *not* a quipu — maximum degree 4, or
degree-3 vertices not on one path — would be a fourth case. Whether such a tree
can be derived equivalent to an LNA is not known here.

**What would settle it.** Check at n = 10 and 11, where there is room for a
non-quipu tree; `quipuForms.canonicalUndirectedForm` already reports the tree for
any relation-free quiver a search reaches, so a non-quipu tree would be visible
as a canonical form with no quipu notation.

---

## H-005 — The class count is (quipus of order n) + (canonical classes) + (non-piecewise-hereditary classes)
*2026-09-13* · **OPEN**

A counting form of H-006. If it holds, the number of classes is computable
without any mutation search once the three counts are known — and the quipu count
already is (F-010's table).

**Evidence.** Holds at n = 9. Untested above.

**Caveat.** Needs every quipu of order n to actually occur as the class of some
LNA of length n, which is true up to 9 but not proved in general.

---

## H-004 — Non-piecewise-hereditary classes become the common case as n grows
*2026-09-13* · **SUPPORTED**

The certified counts are 0, 0, 1, 24, 308 for n ≤ 8, 9, 10, 11 (F-012). The paper
argues the scarcity at small n is an artefact of the sizes that computer search
can reach.

**What would settle it.** These are *certified* counts, a lower bound on the
truth — the criteria are sufficient, not a characterisation. The gap between
certified and actual is unknown and worth measuring at n = 10 by another route.

---

## H-003 — Wider rules are what unlock the heavily overlapping LNAs
*2026-09-13, settled 2026-09-16* · **REFUTED → R-010**

**Its question is answered and its diagnosis is wrong.** The measurement it asked
for is F-021: the rows a search still has to place are exactly the LNAs whose
consecutive relations share two or more arrows -- nothing below that line is ever
left over, and of the 820 above it at n = 9 the whole rule table reaches 34. So
the diagnosis below is right that the rules keep an LNA inside the almost
separate set.

What is wrong is the remedy. The commonest blocking configuration, by a factor
of four, is an *isolated pair* of relations sharing two or more arrows, and its
overlap cannot be reduced by any interior sequence at any width tried -- three,
four and five mutations, and a margin of six (F-022, E-021). It comes apart at an
**end** of the quiver instead, under a rule the framework could not state until
it grew anchored descriptions. Aiming discovery at bigger interior patterns,
which is what this hypothesis asked for, would not have found it. R-010.


Seeding by the quipu theorem and expanding along move orbits places 72% of the
n = 7 table, 57% of n = 8, 45% of n = 9 — and the 34 rules added at length 8
barely moved those numbers. The diagnosis is that the rules found so far mostly
keep an LNA *inside* the almost-separate set the theorem already covers, while
the rows still needing a search are the heavily overlapping ones.

**What would settle it.** Measure, for the rows a search still has to place, what
relation patterns they have; then aim discovery at exactly those patterns rather
than at small ones.

---

## H-002 — The Coxeter polynomial plus the hereditary form settles every merge
*2026-09-12* · **SUPPORTED**

The merge step needs to decide, for classes sharing a Coxeter polynomial, whether
they are one class. The hereditary form does this where it exists, and F-010 says
where it is needed.

**Evidence.** At n = 6, 7, 8, 9 the combination leaves nothing as a candidate.

**Caveat.** It relies on every class having a form. A class with neither a quipu
nor a canonical type nor a certificate would be left as a candidate, and none has
been seen — which is H-006 again.

---

## H-001 — The pair slide holds for every relation length
*2026-09-14* · **CONFIRMED → F-013**

Discovery found the pair slide at relation lengths 3 and 4 only. The suspicion was
that this is an artefact of which window widths fit at the lengths searched, and
that it holds for every length with the same two mutations.

Confirmed the same day: `l = 2..7`, 22 confirmations per direction per length, no
failures. The family is now generated by `lnaMoves.pairSlideRules` rather than
waiting for discovery to reach each member.

**The lesson, which generalises:** a rule family shows up in discovery only at the
widths the search reaches. Absence of a family member from the table is evidence
about the search, not about the mathematics.
