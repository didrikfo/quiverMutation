# Cycle 004 plan (rounds 161-180)

*Planning step, 2026-12-22, written by the chair from `plan/<persona>.md` (six plans, all read). Loose and not binding: phase conferences change it. The human steers by editing this file or `STEERING.md`.*

## Questions of the cycle
All six plans favour the same status for H-023, so the cycle moves its main effort off it (see the decision below). Each question is tied to an H-entry.
1. **H-033, Lemma U / end law at the six non-CI two-family LNAs** (N_14(7), N_16(7), N_17(6), 0033440400, 00334403330, 0044055000). Routes: twisted ring R(A) = sum Hom(A, nu^-k[j]) with non-nilpotent elements on both slopes (theorist); a finite certificate S -> nu^p S[-q] with nu-periodic cone, K0 check first (toolsmith, theorist checks the argument); a stability condition with gldim = s_max (scholar). Refutation side: envelope to large k with a planted wrong slope.
2. **H-033/H-025, non-uniserial objects**: any slope outside the two families, and the groups 34504030, 50505000, 334504030 (skeptic); held-out slope predictions frozen before the run (experimentalist); thick closure of a family not admissible (maverick, `idea`).
3. **H-032, the 14-class of the n = 12 key group of 47** (components 6, 6, 2): an instrument that can say NO, twisted Hochschild / Serre dimensions per component, with controls (experimentalist, maverick); mixed F/R walks as the YES side.
4. **H-034 (new, residue of H-023)** and **H-024/F-055** (exact NO for the 140 pair, q_S-free NO of the 7 pairs: backlog-level, see disagreements). **H-010**: one gap-2 argument by the phase-2 conference or retired.

## Decision on H-023 (weakest claim for three cycles)
**SUPPORTED at its stated scope**, not a proof push (all six plans: Step 4 is a statement about `procedure.py`, no strategy beyond the line-by-line reading exists, more samples cannot close it). Scope: gate-admitted F steps, default gate, J = 0, acyclic parents with minimal relations; evidence E-377, E-382, E-386, F-059, F-060; conditional on F1, F2 (E-381); not proved. The residue is **H-034**, written now. H-023's status line in `research/HYPOTHESES.md` is changed accordingly. H-023 gets two slots in the whole cycle (below) and may not be the weakest claim of cycle 5 by default: the next retrospective names the weakest claim among H-033, H-032, H-034.
Correction (skeptic): a non-author J engine exists (round-157 review, 3 746 steps, cited by F-060). The thin leg is the non-author End(T) certificate (37 steps). Conference-160 agenda item 1 is reworded to that.

## Owed code first
The cycle-3 closing backlog carries no library or docstring change (it carries owed literature and chair housekeeping). Nothing is owed in round 161's toolsmith slot; library work waits for an experiment that needs it.

## Phase focus
- **Phase 1 (161-164): research**, with a **literature part for the scholar only, rounds 161-162**: F1/F2 (per B = K^b(proj B) = D^b(mod B)), a numbered source for (G) and what replaces it for non-CI rings, Happel's Serre functor on stmod of the repetitive algebra, derived invariance of twisted Hochschild dimensions HH^i(A, nu^k), thick subcategories by support for CI (Stevenson, Takahashi; UNVERIFIED), Serre dimension of Fuchsian/Nakayama categories (KOT). Each item ends supported / contradicted / not addressed. Slots in phase 1 research: round 161, **theorist** one reading slot (do E-382 + E-386 cover the 'other' children? if yes, strike them from H-034) and **skeptic** one slot, the non-author End(T) certificate on a fixed-seed sample (~2 000 steps, planted wrong children, 10-minute shards; updates F-060, does not block the status change); then the K0 check for the certificate form and first twisted-dimension computations (toolsmith, experimentalist).
- **Phase 2 (165-168): research, with a proof push on Lemma U at non-CI LNAs in rounds 165-166** (theorist on the argument, toolsmith on the engine, scholar on sources). Strategy named: the twisted operator ring or the finite certificate; dropped at the round-168 conference if the K0 step fails at most of the six or no operator is found, then plain research. H-010: gap-2 argument (theorist) by the round-168 conference or retired from the agenda as unproved.
- **Phases 3-4 (169-176): research.** No problem session planned; the round-172 conference may name one for H-033 if one lemma is left.
- **Phase 5 (177-180): replication plus backlog.** Non-author rebuild of every F-entry written in phases 1-4; backlog sweep (F-058 Q-run and Happel number, p = 19 for the 223 plant, the 18 capped plants of E-398, the pari scripts of rounds 097-119 via `toolsmith_nopari.py`, chair housekeeping of `cycles/003/backlog.md`).

## Loose agenda (ranked; owner; first question)
1. H-033 Lemma U at non-CI: theorist, toolsmith, scholar. Toolsmith: is [S_i] killed by (Phi^p ± 1) for each simple of the six? Theorist: R(A) at CI control N_14(5) then N_14(7).
2. H-033 non-uniserial third slope / held-out slopes: skeptic, experimentalist. K0 classes Euler-orthogonal to both families at 0033440400 and 00334403330; slopes pre-registered.
3. H-032 NO-capable invariant: experimentalist, maverick. Twisted dimensions for k != 0 on LNAs of the three components; controls: certified-join pairs agree, F-055 pairs show whether it separates anything; drop after one round if it has no power.
4. Char-0 run of F-058's five certificates (skeptic, one slot, phase 1).
5. H-034 / H-024 / H-010 as above, as free slots.

## Reading list (scholar, phase 1)
Gulliksen 1974, Avramov-Buchweitz 2000, Eisenbud 1980 for (G); Keller 3.12 / Rickard for F1, F2; Elagin-Lunts and Kikuta-Ouchi-Takahashi for Serre dimension (E-400, KOT Lemma 4.1); Ladkani math/0702060 Sec. 5.2 for E-339's base field; thick subcategories of the graded singularity category of a CI (Stevenson, Takahashi); Happel on stmod of the repetitive algebra (statement number).

## What would count as progress
- H-023 SUPPORTED at scope with H-034 written (done at planning), the 'other' children resolved in round 161, F-060 updated or left as is by the non-author certificate.
- Lemma U proved at one non-CI LNA, or a certified drift / refuted certificate form with a named simple.
- One pair of the 14-class components decided (a certified join, or an invariant that differs, rebuilt by a non-author), or a reasoned statement that twisted/Serre dimensions cannot do it.
- A third or second slope found among non-uniserial objects, or H-033 narrowed to a stated class with a control that could have failed; one pre-registered slope test scored.
- Failure: phases 2-4 sampling H-023/H-034 again; offset tables to larger k presented as a bound; rates reported as fits without a separating control.

## Where the personas disagree
- **When the non-author End(T) sample runs.** Skeptic/toolsmith: first (conference 160). Experimentalist/theorist/maverick: later, one slot. Chair: round 161, one slot, then no more H-023 sampling.
- **q_S-free NO for F-055's 7 pairs and exact NO for the 140 pair.** Toolsmith, scholar rank them; skeptic and experimentalist say q_S already decides and a second NO adds redundancy. Chair: backlog-level (phase 5 or a free slot), not in the main agenda.
- **Lemma U route.** Theorist (operator ring), toolsmith (finite certificate), scholar (stability conditions), maverick (rates first mean more than Lemma U): run side by side in phases 1-2; the round-168 conference picks.
- **Depth-8 T10 run:** not approved (a null cannot change a default); experimentalist would try mixed F/R walks first.
