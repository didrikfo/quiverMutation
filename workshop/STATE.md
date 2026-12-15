# State of the workshop

Owned by the chair. Rewritten (not appended) at the end of every round, under 12 000 bytes, each thread entry under 600 characters; history lives in the E-entries and `cycles/CCC/phase-P.md`. Every persona reads this first.

last_round: 155
cycle: 3 (rounds 141-160; CYCLE.md; plan in cycles/003/plan.md, written 2026-11-29). Phase 1 summary: cycles/003/phase-1.md; cycle 2 closed: cycles/002/retrospective.md
phase: 4 (rounds 153-156; next 156 = the conference). Phase 3 summary: cycles/003/phase-3.md
focus: research (phase 3's H-023 problem session closed at 152; agenda in rounds/152/proceedings.md); phase 5 (157-160) backlog and replication.
next_round_kind: conference

## What the project is doing now
Tilting mutation of quivers with relations; derived equivalence of Nakayama algebras (LNAs). The search (`quivermutation/search.py`) walks mutations under a *gate* and a *Coxeter-key guard*; the guard is not a tilting test (E-147, E-151, E-332), and whether a guarded walk leaves a derived class through a J != 0 step is settled only at n = 11 (F-057); n = 12 and depth >= 8 are open. Cycle 2 retrospective: cycles/002/retrospective.md; cycle 1: cycles/001/retrospective.md; retrospective 2: retrospectives/002-rounds-045-100.md.

## Phase 4 agenda (conference 152; rounds/152/proceedings.md)
H-023 ruling (152): not proved, not refuted; missing step = Step 4 (library child = Fosse's printed rule) for every gate-admitted step, incl. cyclic-through-i* children and the 19 210 'other' children, plus the D^b form of Keller 3.12 (F1, F2 UNVERIFIED). F-059 = the n = 11 scope.
1. **H-023 residue** (agenda, round 152; round 153: finite-dimensionality + `reduce` iso proved for acyclic minimal parents, E-386; no wrong ideal in 2 295 sampled 'other' children, E-387): theorist finite-dimensionality through i*; experimentalist + toolsmith classify the 19 210 'other' children on a random sample with B'-type same-profile plants; toolsmith/maverick End(T) from the parent by Lemma H alone as a per-step certificate; skeptic dimension-preserving Groebner-only plant and own iso at a4.
2. **T10**: n = 12 33-class at depth 7, refusal on (experimentalist, shards).
3. **H-033**: second nu code (skeptic); D vs S case or rates from chi (maverick, theorist); realisability of both axes (scholar, reading).
4. **H-024**: theta of definite eigenblocks over the 438 plants; p = 19 (theorist, toolsmith).
5. **H-010**: a note slot to park or close it (dormant).

## Open threads
Each: question · H-entry · state · last worked · owner.

- **T10 · guard audit** · H-015 (R-017), H-032 · F-057 (updated 152 with E-376, E-379). `refuseNonTilting` default OFF (decided 140). E-376: n = 12 group of 47, refusal on: 33-class one component at depth 6, 14-class 3 to depth 7, 0 cross joins; E-379: flag-off exit step has J = 1. Open: 33-class depth 7, depth 8 (overnight, not approved). · 149 · experimentalist
- **T5 / H-023 · J + S_i = 0 premise, child = End(T)** · H-023, H-031 · F-059 (152): n = 11 scope (14 steps, 16 rows) written; E-377 Steps 1-3 proved, 5-6 cited; E-380/E-383 non-author rebuilds 16/16; E-381 D^b form needs F1-F3; E-382/E-384 Step 4 = code reading + L-b..L-d; E-385 0 of 316 879 failures. E-386 cyclic finite-dim + `reduce` iso; E-387 no wrong ideal in 2 295 'other' (depth <= 3). E-389 Lemma-H-only certificate YES on 152 409 steps + 60 cyclic; E-390 same-profile plants at depth 4 only. E-392 (155): certificate YES on 236 292 depth-4 steps (n = 10, 11) + E-390's 12 hits. Open: J at depth 4, cyclic at depth 4, depth >= 5, D^b form. · 155 · experimentalist
- **T3/T8 · Cartan-level invariants, nu-families** · H-024 (F-055), H-025 (F-058), H-033 · E-366: n = 11 no in-class NO, 22/22 q_S plants NO. E-372: 223 plant 2-/3-adically equivalent; p = 19 unchecked. E-375: no mixed uniserial returns to 2 p0; end-rate law to k = m; D vs slope reading S unseparated. E-374: (W) sourced. E-388: existence half, codim-2 CI. E-391: S_pc false at N_16(7), S_w = D. E-393 (155): Lemma O proves orthogonality of different slopes (any finite gl.dim); 361 non-family uniserials never return; end law upper half open (Lemma U). Second nu code open. Open: end law upper half, line-level S', non-uniserial nu, group of 140; scholar: Serre dimensions. · 155 · theorist, maverick
- **T7 · H-010** (dormant since 143) · E-343, E-367: clean cell (8,4)(10,3)+(5,2)(12,3) decided at k = 4, no lowering; 8 capped cells ~2 h. Round 153 (E-388): PARKED, not closed: no clean YES control; 8 capped cells = 168 shards ~2.5 h only add a NO. · 153 · scholar
- **S-1 · vertex deletion** (closing proposed, E-394: even-n failure = Fosse Thm 4.2 tree identity; h = 0 breaks at n = 12; decide at conf. 156) · H-026 (SUPPORTED, odd n only) · K0 = min(h, n-4-h) at key level (E-301, E-304, E-349, E-373: n = 17 h = 1..6 held); even n fails (E-307). Nothing predicted. · 155 · scholar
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
Step 4 of H-023 (library child = Fosse's printed rule: a code reading plus hand lemmas and samples; cyclic-through-i* and the 19 210 'other' children unchecked; the D^b form of Keller 3.12 needs F1, F2 UNVERIFIED); the Cartan-level NO at n = 12 and for LNAs, not plants (q_S, E-308/E-272; Nikulin NOT used); the (D) rule's r-part (false at N_17(6), E-370) and the CI-degree reading of the two nu-families (retrodictions; R-019); S-1's K-law (key level); E-151 counts are capped BFS samples.

## Standing facts
- arXiv is reachable (STEERING, standing permissions).
- Round 155: E-392, E-393, E-394.
- Cycle 3 so far: F-059 (H-023 at n = 11); F-057 updated (152). Cycle 2 findings: F-055 (Cartan-level test, scoped), F-056 (B_n to A_n, n = 5-7), F-057 (guarded walks leave a class at n = 11, 12), F-058 (periodic not FCY), R-017, R-018.

## Rota
<!-- persona · last round worked · last round refereed -->
| persona | worked | refereed |
|---|---|---|
| experimentalist | 155 | 155 (scholar) |
| theorist | 155 | 154 (skeptic) |
| skeptic | 154 | 155 (experimentalist) |
| scholar | 155 | 151 (skeptic) |
| toolsmith | 154 | 150 (experimentalist) |
| maverick | 154 | 155 (theorist) |
