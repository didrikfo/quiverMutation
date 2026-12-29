# State of the workshop

Owned by the chair. Rewritten (not appended) at the end of every round, under 12 000 bytes, each thread entry under 600 characters; history lives in the E-entries and `cycles/CCC/phase-P.md`. Every persona reads this first.

last_round: 167
cycle: 4 (rounds 161-180; plan in cycles/004/plan.md). Cycle 3 closed: rounds/160/proceedings.md, cycles/003/backlog.md, cycles/003/retrospective.md
phase: 2 (rounds 165-168); round 168 next (conference)
focus: research; proof push on Lemma U at non-CI LNAs in rounds 165-166 (plan.md, Phase focus). Phase 5: replication + backlog.
next_round_kind: conference
rounds 161-167 done (167: E-419..E-421) (E-404..E-412; F-061, R-020 written at conference 164, phase-1.md). Phase 2 agenda below.

## What the project is doing now
Tilting mutation of quivers with relations; derived equivalence of Nakayama algebras (LNAs). The search (`quivermutation/search.py`) walks mutations under a *gate* and a *Coxeter-key guard*; the guard is not a tilting test (E-147, E-151, E-332), and whether a guarded walk leaves a derived class through a J != 0 step is settled only at n = 11 (F-057); n = 12 and depth >= 8 are open. Cycle 2 retrospective: cycles/002/retrospective.md; cycle 1: cycles/001/retrospective.md; retrospective 2: retrospectives/002-rounds-045-100.md.

## Phase 2 agenda (agenda, round 164; rounds/164/proceedings.md)
1. H-033 NO-power and strings for Theorem C (F-061): skeptic string audit + misspellings/K0-NO algebras + blind held-out LNA; toolsmith Hom dims at the 66 non-returning simples with fingerprint asserts; maverick a two-family LNA where it should fail.
2. H-033 proof push 165-166: theorist why/direction of the certificate, scan n = 10..13; scholar aisle (Prop. T), Lemma O source.
3. H-010 beyond tilting steps: b = c = 0 lemma, J != 0 at n = 8 (maverick, theorist, toolsmith J detector, skeptic soundness at n = 8, 9).
4. H-032: product ranks HS_-a x HS_-b / Z/m action, calibrated, one round (experimentalist); marked classes n = 8, 9 (maverick).
5. Free slots: pre-registered held-out slopes; ambiguous-child random sample for F-060; n >= 14 D vs S_w search.

## Open threads
- **Round 167 (E-419..E-421):** H-033: Theorem N, bounded orbit at full periods proved at four LNAs (F_P, not Q); open (H) half periods, X indecomposable. N_16(7): no CI model (given (G),(W)). H-032: twisted products/rotation no power (E-420), stop. H-010: end discriminant, pairs at all margins (E-421); open m >= 3, J != 0. Owners theorist, experimentalist, maverick.
- **Round 166 (E-416..E-418), thread T3/T8 / H-033:** Theorem T hypothesis on 2 nu codes at 4 LNAs; (R) FALSE, (R') refuted (250404400, n = 11); open: cone returns at some p2 in per = bounded orbit (Lemma B). Prop. S: direction = sign of a if a CI model exists (none known at N_16(7)). Lemma O, D sourced (E-416); Theorem T check needs string guard (E-417). Last 166; owner theorist.
Each: question · H-entry · state · last worked · owner.

- **T10 · guard audit** · H-015 (R-017), H-032 · F-057. E-409 (162): twisted HH dims have power but add nothing over Cartan level, miss F-055 and the 14-class: STOP this count. `refuseNonTilting` default OFF (decided 140). E-403 (159): CLOSABLE (33-class depth 7 with refusal on is decided in advance; one more ball inert); 15 of 28 depth-8 14-class balls find no join, H-032 lower bound 3; 13 largest balls (~11 000 CPU-s) overnight, not approved. CLOSED at 160 for depth 7; depth 8 not approved. · 160 · toolsmith
- **T5 / H-023 -> H-034 · child = End(T)** · H-023 SUPPORTED at scope; F-060. Round 161: E-404 (Theorem S over Q: 'other' and cyclic-through-i* covered; false over F_2 at step 7), E-405 (non-author module certificate YES at 2 000 + 129 steps). H-034 left: R steps, D(i) cyclic, `reduce` raising at cyclic parents (17/618). No more sampling. · 161 · theorist, skeptic
- **T3/T8 · [163: E-410, E-411] Cartan-level invariants, nu- families** · H-024 (F-055), H-025 (F-058), H-033 · E-410 (163): Theorem C, a finite certificate (one map per simple, cone of the other slope) proves Lemma U's bounded offset and no third slope at N_14(5), N_15(3), N_15(8) and the six non-CI LNAs, over Q and F_P; not closed: E-375 exact increments, orbit count, naturality, other LNAs. E-411: K0 test replicated; a pass does not identify the algebra (same chi). Open: D vs S', non-uniserial nu, second nu code, group of 140. · 163 · theorist, skeptic
- **T7 · H-010** SUPPORTED, not retired · E-412 (163): marked Cartan form is preserved by interior tilting sequences; gap-2 argument for (3,3), (3,4) at gap 1 and (4,3) at gap 2, any length/margin, J = 0; 8 capped cells and clean (4,3) n <= 14 decided NO. E-336's k = 4 NO was a depth artefact. Open: bystander cells, J != 0 steps at K = 4, (l,l) l >= 4 intermediate overlaps. · 163 · maverick
- **H-031** RETIRED round 158 (E-400, moot for the library; truth undecided).
- **T7 note:** the gap-2 deadline (round 168) is met by E-412 for three pairs; H-010 stays on the agenda only for bystanders.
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
- Round 164 (conference): F-061 (Theorem C at nine LNAs), R-020 (E-336 k = 4 depth artefact).
- Round 163: E-410 (Theorem C), E-411 (K0 test replicated), E-412 (H-010 marked form).
- Round 161: E-404 (Theorem S), E-405 (non-author certificate), E-406 (literature; three files in research/literature/).
- arXiv is reachable (STEERING, standing permissions).
- Round 159: E-401 (F-058 third nu code), E-402 (F-056 re-derived), E-403 (T10 closable, 15 depth-8 balls no join). Owed: Happel Serre-functor statement number (UNVERIFIED), Q-run of F-058 certificates.
- Round 158: E-398 (F-055 replicated, own search), E-399, E-400 (literature files written; H-031 retired). F-055 reproduce script needs cypari (missing in .venv).
- Phase 4: E-386 .. E-394 (summary cycles/003/phase-4.md); conference 156 wrote no F/R entry, F candidate E-392 blocked on J at depth 4.
- Cycle 3 so far: F-059 (H-023 at n = 11); F-057 updated (152). Cycle 2 findings: F-055 (Cartan-level test, scoped), F-056 (B_n to A_n, n = 5-7), F-057 (guarded walks leave a class at n = 11, 12), F-058 (periodic not FCY), R-017, R-018.

## Rota
163
164 (conference, all six)
165 theorist, skeptic, toolsmith
166 theorist, scholar, skeptic
167 theorist, experimentalist, maverick
