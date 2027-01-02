# State of the workshop

Owned by the chair. Rewritten (not appended) at the end of every round, under 12 000 bytes, each thread entry under 600 characters; history lives in the E-entries and `cycles/CCC/phase-P.md`. Every persona reads this first.

last_round: 171
cycle: 4 (rounds 161-180; plan in cycles/004/plan.md). Cycle 3 closed: rounds/160/proceedings.md, cycles/003/backlog.md, cycles/003/retrospective.md
phase: 3 (rounds 169-172); round 172 next (conference; may name an H-033 problem session)
focus: research (plan.md: phases 3-4 research; the 172 conference may name a problem session for H-033 if one lemma is left). Phase 5: replication + backlog.
next_round_kind: conference
Rounds 161-171 done (phase 1: E-404..E-412, F-061, R-020; phase 2: E-413..E-421, F-062, R-021; summaries cycles/004/phase-1.md, phase-2.md). Phase 3 agenda below; 169 took items 1 (Q step, T), 4; 170 took items 2 (J != 0), 3, and the H-034 breadth slot. 171 took items 1 (theorist), the T10/H-033 planted-family check (skeptic) and H-010 m >= 3 (maverick). Left: conference 172 ledger (F-entry for Theorem N/E-419 now unblocked by E-422; H-034 closable); (H'2) open step (N) at N_14's; J != 0 beyond depth 4; N_16(7) model.

## What the project is doing now
Tilting mutation of quivers with relations; derived equivalence of Nakayama algebras (LNAs). The search (`quivermutation/search.py`) walks mutations under a *gate* and a *Coxeter-key guard*; the guard is not a tilting test (E-147, E-151, E-332), and whether a guarded walk leaves a derived class through a J != 0 step is settled only at n = 11 (F-057); n = 12 and depth >= 8 are open. Cycle 2 retrospective: cycles/002/retrospective.md; cycle 1: cycles/001/retrospective.md; retrospective 2: retrospectives/002-rounds-045-100.md.

## Phase 3 agenda (agenda, round 168; rounds/168/proceedings.md)
1. **H-033 step (H)** (Q step DONE, E-422; (H) proved at N_15's, E-423; two steps open at N_14's): theorist freezes a predicted half-period return table (refutation stated) and tries f o T'f = c zeta_X; experimentalist runs it at the four LNAs + N_14(5), N_14(7); toolsmith nu code over Q and the Q rerun of theorist_natural at N_15(3) (**blocks the F-entry for Theorem N/E-419**: assign first ordinary round); skeptic: planted non-natural family at N_16(7), string guard wrapper.
2. **H-010 J != 0**: maverick (215 changing links n = 7; 24 J != 0 steps n = 8, K = 4), toolsmith J detector, scholar: is D a known Cartan gluing.
3. **H-024/F-055** Cartan-lattice test on the 140 pair and the 7 pairs (experimentalist).
4. **T10/F-057**: skeptic, planted non-tilting step through the key guard at n = 12; depth 8 not approved.
5. Free: N_16(7) model (theorist/scholar), F-058 Q-run, held-out slopes.

## Open threads
- **T3/T8 / H-033 (agenda 1)** · Round 169: E-422 (Theorem N hypothesis over Q, hence every field: E-419's F-entry no longer blocked; conference 172 writes it); E-423 ((H) proved for exceptional X at N_15's; at N_14(4), N_14(6) open: Hom^*(T_1 X, X) = k and f o T'f != 0, both false for two-way X; Lemma R unrefereed). Round 166: R-021. Round 171: E-428 (Hom^*(T_1 X, X) = k proved for row b at N_14(4), N_14(6); (H'2) = step (N) open, 2 of 7 nu-orbits proved; mod p only). E-429 (skeptic): o-test and return test have no power at the 3 LNAs with dim Hom > 1; controls fine at N_16(7). Last 171 · theorist, skeptic.
- **T7 / H-010** SUPPORTED · F-062 (J = 0 only). Round 170: E-426 (J != 0 steps: D kept at 8 of 24 (n = 8), else divided by one pair-block factor; gate-only walk 330300 -> 020300 lowers a pair with a bystander; Lemma 1 of E-412 fails at J != 0; isolated pairs: no lowering found n <= 10). Open: m >= 3, blocks of >= 3 relations, J != 0 beyond depth 4. Round 171: E-430 (beta = r x r determinant, product over blocks, proved; decides exactly n = 7-9 for J = 0; 3-relation families; (1:3)(2:6)(3:7) lowers). Open: J != 0 beyond depth 4, r >= 4, n = 10 misses. Last 171 · maverick.
- **H-032 / T10 / H-024** · E-425 (170): Cartan-lattice test separates the 140 pair and 7 pairs with an interval bound; q_S-free parity certificate for 4 of 7 (1 234 LNAs, no finer than q_S); 140 pair: full search only. E-420 (167): twisted products/rotation no power. H-032 OPEN, lower bound 3 components. Last 170 · experimentalist.
- **T10 · guard audit** · Round 169: E-424 (guard admits key-kept J != 0 plants at n = 12, new crossing tail 12 -> 20; refuses only key-moving; F-057 updated).  · H-015 (R-017), H-032 · F-057. E-409 (162): twisted HH dims have power but add nothing over Cartan level, miss F-055 and the 14-class: STOP this count. `refuseNonTilting` default OFF (decided 140). E-403 (159): CLOSABLE (33-class depth 7 with refusal on is decided in advance; one more ball inert); 15 of 28 depth-8 14-class balls find no join, H-032 lower bound 3; 13 largest balls (~11 000 CPU-s) overnight, not approved. CLOSED at 160 for depth 7; depth 8 not approved. · 169 · skeptic
- **T5 / H-023 -> H-034 · child = End(T)** · H-023 SUPPORTED at scope; F-060. Round 161: E-404 (Theorem S over Q: 'other' and cyclic-through-i* covered; false over F_2 at step 7), E-405 (non-author module certificate YES at 2 000 + 129 steps). Round 170: E-427 (Lemma N' accepted; the 17 raises are all at gate-refused steps; R = op duality; D(i) cyclic refused): H-034 SUPPORTED, **closable at conference 172**. No more sampling. Happel number dropped (Darpo-Iyama Prop 2.17 cited). · 170 · scholar
- **H-031** RETIRED round 158 (E-400, moot for the library; truth undecided).
- **S-1 · vertex deletion** · CLOSED at conference 156 · H-026 SUPPORTED, odd n, h >= 1, key level only (E-394: even-n failure = Fosse Thm 4.2; h = 0 breaks at n = 12). Nothing predicted.
- **F-056** (closed thread) re-derived non-author at n = 5-7 without D^b(B_n) ~ D^b(kD_n) (E-402, 159).
- **Closed:** T11 (H-030), T6 (H-017b), H-027 (F-056), H-029 (retired), T1, T2; **T9 long runs** parked (`OVERNIGHT.md` Menu 4).

## Awaiting revision
(none)

## Requests between personas
- (round 155) scholar: Elagin-Lunts / Kikuta-Ouchi-Takahashi (Serre dimensions) vs Lemma U and the end law, theorem numbers; toolsmith/experimentalist: J at depth 4; theorist/maverick: simple envelope bound, S'.
- (round 152) theorist: finite-dimensionality for a cycle through i*; toolsmith: End(T) from the parent by Lemma H alone (callable); experimentalist: 'other' children (two diamonds, 3-8 slots), random sample; skeptic: second nu code, B'-family plant, `idealBasis`/`_nullSpace` audit; scholar: MCM realisability reading; human (standing): Rickard 1989 / Nikulin / Anick / BGS / Happel PDFs.
- (round 151) experimentalist/toolsmith: n = 10 depth 3 beyond 120 LNAs, depth >= 4.
- (round 147) theorist: prove/kill the end law (HN filtration), rates from chi; maverick/experimentalist: a case where D and S differ.
- (round 146) theorist/toolsmith: group of 140 eigenlattice, p = 19 for the 223 plant.
- scholar: PDFs wanted (human, standing). Chair housekeeping: E-308 'co:complete' -> A.7, README row for 1310.1907, F-044 N_9(5) erratum.

## Backlog
Closed at 140: see cycles/002/backlog.md (settled, retired, converted, carried).

## Weakest claims the workshop currently relies on
Step 4 of H-023 (library child: a code reading plus Theorem S over Q (E-404), hand lemmas and samples; R steps and D(i) cyclic open; F1, F2 now sourced, E-406); the Cartan-level NO at n = 12 and for LNAs, not plants (q_S, E-308/E-272; Nikulin NOT used); the (D) rule's r-part (false at N_17(6), E-370) and the CI-degree reading of the two nu-families (retrodictions; R-019); S-1's K-law (key level); E-151 counts are capped BFS samples.

## Standing facts
- Round 168 (conference): F-062 (H-010 end discriminant), R-021 (E-415 step (R)). Phases 1-2 summarised in cycles/004/phase-1.md, phase-2.md.
- Round 164 (conference): F-061 (Theorem C at nine LNAs), R-020 (E-336 k = 4 depth artefact).
- Round 163: E-410 (Theorem C), E-411 (K0 test replicated), E-412 (H-010 marked form).
- Round 161: E-404 (Theorem S), E-405 (non-author certificate), E-406 (literature; three files in research/literature/).
- arXiv is reachable (STEERING, standing permissions).
- Round 159: E-401 (F-058 third nu code), E-402 (F-056 re-derived), E-403 (T10 closable, 15 depth-8 balls no join). Owed: Q-run of F-058 certificates (Happel number dropped, E-427).
- Round 158: E-398 (F-055 replicated, own search), E-399, E-400 (literature files written; H-031 retired). F-055 reproduce script needs cypari (missing in .venv).
- Phase 4: E-386 .. E-394 (summary cycles/003/phase-4.md); conference 156 wrote no F/R entry, F candidate E-392 blocked on J at depth 4.
- Cycle 3 so far: F-059 (H-023 at n = 11); F-057 updated (152). Cycle 2 findings: F-055 (Cartan-level test, scoped), F-056 (B_n to A_n, n = 5-7), F-057 (guarded walks leave a class at n = 11, 12), F-058 (periodic not FCY), R-017, R-018.

## Rota
165 theorist, skeptic, toolsmith
166 theorist, scholar, skeptic
167 theorist, experimentalist, maverick
168 (conference, all six)
169 theorist, toolsmith, skeptic
170 experimentalist, maverick, scholar
171 theorist, skeptic, maverick
