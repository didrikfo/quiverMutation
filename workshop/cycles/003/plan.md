# Cycle 003 plan (rounds 141-160)

Chair's merge of the six persona plans (`plan/<persona>.md`). Not binding; each phase conference revises it. Written 2026-11-29. The human can steer by editing this file or `STEERING.md`.

## Questions of the cycle
1. **Is H-023 a theorem for the steps the library takes? (T5 · H-023)** The weakest claim for a second cycle; all six plans name it. Statement: monomial acyclic parent + gate-admitted J = 0 => child = End(T). Theorist writes the argument (End(T) as Hom matrix of the summands, child quiver = Gabriel quiver of End(T) on E-357's 14 steps, then in general); scholar marks Oppermann 1504.02617 Thm 1.1 + E-128 + E-193, Aihara-Iyama, KY/DWZ supported / contradicted / not addressed and states the residual; toolsmith builds the linear-algebra End(T) certificate (child arrows into End(T), relations, dimensions) with planted wrong-ideal controls; skeptic searches where E-345 never reached (cyclic children, n = 7, non-monomial wrong ideals, a modulus planted through the mutated vertex).
2. **Is each SNF class of a key group one walk component when `refuseNonTilting` is on? (T10 · H-032, H-015)** Experimentalist: n = 11 (72 = 13 + 59) and n = 12 (47 = 14 + 33), component counts by depth, with a control that no SNF-crossing pair is joined. Toolsmith sizes the n = 12 depth-8 run and a shard plan; no overnight run is approved here (see disagreements).
3. **F-055's NO side without q_S (T3 · H-024).** Theorist: planted pair, same charpoly and q_S, different Z[Phi]-class (Latimer-MacDuffee), through `theorist_zcong.py`; toolsmith: exact or interval certificate for the group of 140. Skeptic: trace every NO to its use of Nikulin 1.13.3 and correct the three places (STATE weakest-claims, F-055 "what it does not say", the retrospective's PDF request) or show a NO that needs class = genus.
4. **Why two nu-orbit families (T8 · H-025, H-033 new).** Theorist: (p, r) by hand from the Kupisch series of 050404400 and N_14(4); maverick: pre-registered formula then N_16(8), controls N_15(7), N_11(4); skeptic: does the nu code decide isomorphism or only dimension vectors (uniserial lemma)? Scholar: is FCY of kA_n/rad^l in print? Maverick, once the toolsmith's nu over non-uniserials exists: do non-uniserial objects return, and in which family.
5. **S-1 · H-026 at n = 17, h >= 4 (experimentalist, with the int64 key).** Sized first; if not 10-minute shards, proposed for `OVERNIGHT.md` or retired; not carried again. **H-010 (T7):** theorist, gap-2 argument done or its exact missing step; experimentalist proposes retiring the 9 capped cells unless a longer run is approved.

## Owed code first
Round 141, toolsmith's slot: `isTiltingAtVertex` illegal-relation refusal (E-351) and `isMutable` upstream-cycle refusal (R-018), each with a regression test and a timing. Skeptic referees it against the pre-registered rule: F-041 counts unchanged; E-318/E-323 and seeds 514/3277 still refused. Carried twice already: if not done in 141, the phase-1 conference chair makes it or declines it with a reason recorded in `research/`. `canonicalKey`/guard docstring wording: check at the same time.

## Phase focus
* **Phase 1 (141-144): research, with partial literature.** Scholar rounds 141-142 (H-023 chain; FCY of Nakayama algebras with homogeneous relations, F-058 prior art; owed literature files as time allows). Theorist one slot (Latimer-MacDuffee/Taussky; Ladkani 1001.4765, math/0610685). Maverick one slot (Serre functor / AR translation on vect-X(2,a,b); Iyama-Takahashi 1012.5954). Everyone else research.
* **Phase 2 (145-148): research.** Questions 2-4 start; theorist prepares the H-023 argument.
* **Phase 3 (149-152): problem session on H-023.** Argued for by theorist, skeptic, toolsmith, scholar, maverick and experimentalist (the weakest claim for two cycles; CYCLE.md names this case). Split: theorist = the argument step by step; skeptic = counterexample on each step; scholar = citation match; toolsmith = lemma checks at n = 7-9 and the certificate; experimentalist = the n = 7 and cyclic-child comparison with planted wrong ideal; maverick = "is the gate's step an Okuyama-Rickard complex". Conference rules proved / refuted / exact missing step.
* **Phase 4 (153-156): research.** Questions 2-5 continue.
* **Phase 5 (157-160): backlog and replication in 157-159, all personas; 160 is the closing conference.** Non-author rebuild of every F-entry written this cycle (cycle 2's replication narrowed three scopes), then backlog: retire H-031 as moot for the library if the scholar's match finds no library step it covers; owed literature files (KLM 1203.5505, 0906.4987, 1101.3233, math/0702060); retire LdlP math/0611532, Lenzing 1909.10362, math/0101145, 0906.3422, Forre 2.6, Bruning 5.1 unless cited; the E-306 78/78 rebuild decision.

## Loose agenda (ranked; owner · first question)
1. H-023 · theorist (argument), scholar (chain), toolsmith (certificate), skeptic (plants). Round 141: scholar chain, toolsmith owed code, skeptic referee.
2. H-032 refusal test · experimentalist; toolsmith sizing.
3. H-024 planted pair · theorist; Nikulin audit · skeptic.
4. H-025 / H-033 · theorist (formula), maverick (N_16(8)), skeptic (nu code), scholar (prior art).
5. S-1 n = 17 and H-010 · experimentalist, theorist.

## Reading list (phase 1)
Oppermann 1504.02617 Thm 1.1 (source in `research/literature/sources`; cite version); Aihara-Iyama 1009.3370 Thm 2.32; Keller-Yang 0906.0761 Lemma 2.10; DWZ 0704.0649 Thm 4.6; Chan-Darpö-Iyama-Marczinzik 2012.11927; Ladkani 1001.4765, math/0610685; Latimer-MacDuffee/Taussky; LMR 2112.15587 Sec. 3-4; Iyama-Takahashi 1012.5954v2; KLM 1203.5505. Cite theorem numbers only after matching them in the LaTeX.

## What would count as progress
* H-023: an F-entry at monomial acyclic library scope (all n, at most one cited theorem UNVERIFIED), or a conference ruling that names the single missing step, or a refutation; H-031 settled.
* H-032: component counts per SNF class with the refusal on and a no-crossing control, an E-entry and a status line (or a thin-ball outcome stated).
* H-024: a planted q_S-independent NO for F-055 with either verdict, and the Nikulin wording corrected in all three places.
* H-025/H-033: the (p, r) formula tested at N_16(8) or retired, and the dimension-vector loophole closed or narrowed.
Failure: H-023 still resting on computation at n <= 6 at round 160; an H-023 F-entry written on that evidence alone.

## Where the personas disagree
* **Overnight T10 run (n = 12, depth 8).** Theorist: not worth requesting while F-057's NO rests on H-023; toolsmith sizes only; experimentalist runs the refusal-on balls within 10-minute shards. Plan: no overnight request this cycle unless sizing shows it decides H-032.
* **H-031.** Theorist: retire as moot for the library; scholar: only after the phase-1 match. Decided in phase 5.
* **Explanation of two families.** Scholar: parity split (cheap, round-140 guess); maverick: parity separates families but gives no slopes, wants the Fuchsian formula. Both are run; the formula is pre-registered first.
* **Order in H-023.** Toolsmith builds the certificate first; scholar reads first (cheaper). They run in parallel in phase 1.
