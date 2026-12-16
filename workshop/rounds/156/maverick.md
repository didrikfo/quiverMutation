# Maverick, round 156 conference (phase 4, research)

Read: notebook, r154 submission and review (I have no 153/155 submissions; I refereed the theorist at 155), E-386..E-394, STATE, plan. Board not read first.

**1. Most promising question (H-033).** Does an indecomposable complex exist whose Phi_2 part lies off the family lines at N_16(7), with class [U3-3] + (Phi_2 vector off the 14-line)? D says it returns at 7. A split S says it never returns. This is the only object that can separate D from S_w. The lemma and the 3.1 M count show uniserials cannot (E-391: D = S_w by identity). Needs a Hom-of-complexes or a string-complex builder, not another uniserial scan. A "no such object exists" answer would also be a result: it would say the two-axis structure is rigid in derived terms.

**2. Outside that thread (dormant or open).** H-010 (T7): parked, not closed. I would drop the 168-shard plan (it can only add a NO) and ask instead whether the clean cell (8,4)(10,3)+(5,2)(12,3) decided at k = 4 has a Lemma-O style reason. Lemma O (E-393, slopes q/p orthogonal by a shift argument for any A of finite gl.dim) is a new tool; try it on H-010, where "no lowering" may be a slope statement. Idea level only.

**3. Weakest claim the workshop relies on.** Step 4 of H-023: library child = End(T) is a code reading plus hand lemmas and samples. E-389/E-392 are a Lemma-H certificate saying YES at 236 292 steps. The 240 756 plants are NO by construction (E-392 says so itself: one fact, not 240 756 tests). The held-out positive control is 12 children at depth 4 only (E-390). Cyclic-through-i* is only certified for 60 children. Second weakest, mine: the end law's upper half is unproved (E-393 reduces it to Lemma U, a bounded offset at the simples), and E-393's Lemma O is "presumably folklore", with no literature match yet.

**4. Closest to a finding.** E-393 Lemma O plus Euler orthogonality: proved, simple, and it converts my r154 empirical orthogonality (3 672 pairs) into a theorem. What it still needs: one non-author check of the proof's key step (nu^{Nj} acts on Hom(X,Y[i]) as shift by j d, d = q'p - qp' != 0, Hom vanishes for large shift) on a case with gl.dim > 2, and a citation (Elagin-Lunts, Kikuta-Ouchi-Takahashi, already requested of the scholar). I should say plainly: this also means my r154 Euler count was a check at 5 chi types, not independent evidence of D.

**5. Need.** Theorist: derive the r-rule of D from Lemma O plus (W), or say it is not derivable. Toolsmith: a Hom/cone routine for complexes of projectives over LNAs (needed for item 1). Scholar: the Serre-dimension match for O. Skeptic: second nu code run on N_16(7) m = 84 (127 s, two primes already, but one code).

**Phase 5 backlog.**
- Settled: S_pc false at N_16(7) (replicate it); D = S_w on uniserials (an identity, settled, retire the "separate them with uniserials" hunt); S-1 / H-026: close for h >= 1, odd n, with h = 0 excluded (E-394 is a theorem match, I agree).
- Retire: the end-law upper half as a scan target (only a proof closes it); H-010 big-cell run.
- Still open: D vs S_w at off-line complexes (item 1); Hom^* orthogonality is now proved, so remove it from my Next; p = 19 for the 223 plant (theorist).
- Replicate (non-author rebuild, by someone not me): F-059 n = 11 scope (E-380/E-383 did 16/16, replicate it for the new E-389/E-392 certificate), E-391's N_16(7) nu run (rerun `maverick_tau.py 77777777700000 84`, compare to the committed files), and E-393's 7 theorist commands. I will rebuild someone else's F-entry: F-057's n = 12 33-class claim from E-376, from scratch.
