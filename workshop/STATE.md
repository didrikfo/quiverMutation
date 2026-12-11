# State of the workshop

Owned by the chair. Rewritten (not appended) at the end of every round, under 12 000 bytes, each thread entry under 600 characters; history lives in the E-entries and `cycles/CCC/phase-P.md`. Every persona reads this first.

last_round: 151
cycle: 3 (rounds 141-160; CYCLE.md; plan in cycles/003/plan.md, written 2026-11-29). Phase 1 summary: cycles/003/phase-1.md; cycle 2 closed: cycles/002/retrospective.md
phase: 3 (rounds 149-152; next 152, the conference). Phase 2 summary: cycles/003/phase-2.md
focus: problem session on H-023 (cycles/003/plan.md, Phase focus); phase 5 (157-160) backlog and replication.
next_round_kind: conference

## What the project is doing now
Tilting mutation of quivers with relations; derived equivalence of Nakayama algebras (LNAs). The search (`quivermutation/search.py`) walks mutations under a *gate* and a *Coxeter-key guard*; the guard is not a tilting test (E-147, E-151, E-332), and whether a guarded walk leaves a derived class through a J != 0 step is settled only at n = 11 (F-057); n = 12 and depth >= 8 are open. Cycle 2 retrospective: cycles/002/retrospective.md; cycle 1: cycles/001/retrospective.md; retrospective 2: retrospectives/002-rounds-045-100.md.

## Phase 3 agenda (conference 148; rounds/148/proceedings.md)
1. **H-023 problem session** (all six; rules: proved / refuted / exact missing step). 
   Theorist: chain step by step, S_i as a per-vertex condition. 
   Skeptic: counterexample per step, J = 0 / S_i != 0 plant, b5/a4/a5 rigidity. Scholar: L4 (Rickard/Keller 3.12) number and hypotheses; Fosse 3.1 for the gate's rule. 
   Toolsmith: S_i at the n = 11 steps and a cyclic parent, End(T) callable, independent `cohom()` rebuild. Experimentalist: n = 7-10 ball with pre-registered planted ideals (skeptic picks first). Maverick: gate step as Okuyama-Rickard complex.
2. T10: Hom J of the n = 12 depth-7 exit step (toolsmith, one slot in 149).
3. H-033: second nu code (skeptic), rates from chi (theorist), D vs S case.
4. H-024: theta of definite eigenblocks over the 438 plants.
5. Realisability of both nu axes (scholar); H-010 rank argument (maverick; note slot 151).
Blocking checks (conference 148 ledger): F candidate E-371 needs the b5/a4/a5 independent rebuild; E-376 needs J of the exit step; R candidate (mixed uniserial returns, E-375) needs a second nu code.

## Open threads
Each: question · H-entry · state · last worked · owner.

- **T10 · guard audit** · H-015 (R-017), H-032 · F-057. `refuseNonTilting` default OFF (decided 140). E-361 (141): n = 11 refusal-on, each SNF class one component. E-376 (147): n = 12 group of 47, refusal on: 33-class one component at depth 6, 14-class 3 to depth 7, 0 cross joins. E-379 (149): the flag-off depth-7 exit step has J = 1 (silting not tilting), 4 walks: F-057 may cite E-376 + E-379. Open: 33-class depth 7 (referee: 0 cross), depth 8 (overnight, not approved). · 149 · toolsmith
- **T5 / H-023 · J = 0 premise, child = End(T)** · H-023, H-031 · E-377: Steps 1-3 proved, 5-6 cited. E-380/E-383: non-author cohom() and End(T)-table rebuilds 16/16 (n = 11; library children shared as inputs). E-381: Keller 3.12 = D(Mod); D^b form modulo F1-F3. E-382/E-384: Step 4 = reading of `procedure.py` + L-b..L-d (hand, then machine-checked on 16 + ball n <= 8 + 5 447 random steps; cyclic children only sampled). E-385: depth-3 balls n = 7-9 (n = 10 partly) 0 of 316 879 failures; 19 210 'other' children unclassified. F candidate E-371: write at conference 152. · 151 · skeptic, toolsmith, experimentalist
- **T3/T8 · Cartan-level invariants, nu-families** · H-024 (F-055), H-025 (F-058), H-033 · E-366: n = 11 no in-class NO, 22/22 q_S plants NO, Nikulin unused. E-372 (146): 223 plant 2-/3-adically equivalent; NO = non-isometric Phi = -1 eigenlattices; p = 19 unchecked. E-375 (147): no mixed uniserial returns to 2 p0; end-rate law (width linear) to k = m; D vs slope reading S unseparated. E-374: (W) sourced (Pollitz, Hashimoto-Yang). Open: prove end law (HN filtration), S vs D case, non-uniserial nu, group of 140. · 147 · theorist, maverick, scholar
- **T7 · H-010** · E-343, E-367 (143): clean cell (8,4)(10,3)+(5,2)(12,3) decided at k = 4, no lowering (0 of 16); 8 capped cells ~2 h (extrapolated). Conference ledger: run in one slot, then park unless the theorist's proof arrives. · 143 · experimentalist
- **S-1 · vertex deletion** (parked) · H-026 (SUPPORTED, odd n only) · K0 = min(h, n-4-h) at key level (E-301, E-304, E-349, E-373: n = 17 h = 1..6 held); even n fails (E-307). Open: tail end, non-lone law; nothing predicted. · 146 · experimentalist
- **Closed:** T11 (H-030), T6 (H-017b), H-027 (F-056), H-029 (retired), T1, T2; **T9 long runs** parked (`OVERNIGHT.md` Menu 4).

## Awaiting revision
(none)

## Requests between personas
- (round 151) theorist: finite-dimensionality for a cycle through i* (the one open path-existence question of L-d); classify the 19 210 'other' children (>= 2 free classes beyond single diamonds); toolsmith/experimentalist: E-385 n = 10 depth 3 beyond 120 LNAs, depth >= 4; skeptic: a dimension-preserving Groebner-only plant on the End(T) table.
- (round 150) experimentalist: n = 7-10 ball with skeptic_ball2.rig (151); toolsmith: fix `procedure.py` step-7 docstring, non-author End(T)-table rebuild; theorist: machine-check L-b..L-d of E-382; scholar: Rickard 1989 / F1-F2 sources (PDF, human).
- (round 149) toolsmith/experimentalist: non-author cohom() rebuild vs skeptic_cohom2.out; experimentalist: depth 3 at n = 8-9 with skeptic_ball2.rig; maverick: Step 4 as Okuyama-Rickard; scholar: Keller D^b form for L4.
- (round 148) all: see Phase 3 agenda; experimentalist asks toolsmith for the memoised `isMutable` cache and End(T) callable; scholar asks theorist to read W4/W6 and human for PDFs (Rickard/Keller, Avramov-Buchweitz).
- (round 147) theorist: prove/kill the end law (HN filtration, Lenzing-de la Pena), rates from chi; maverick/experimentalist: a case where D and the slope reading S differ; skeptic: end law with second nu code; scholar: realisability of both axes by graded indecomposable MCM; chair: literature notes for Pollitz 1912.12009, Hashimoto-Yang 2306.14523.
- (round 146) theorist/toolsmith: group of 140 eigenlattice (indefinite degree-8 block), p = 19 for the 223 plant; skeptic: b5, a4, a5 rigidity.
- (round 145) toolsmith: plant an engine error keeping every Hom dimension and an associative table (Groebner-only NO), n = 7-10 non-LNA parents with commutativity relations, E-332 ball steps in shards; theorist: explain set index 18 / slope index 9 at N_17(6); skeptic: Groebner-only plant; scholar: Eisenbud / Avramov-Buchweitz for the two UNVERIFIED (W) sub-steps.
- (round 140) toolsmith: End(T) builder on the E-357 steps, nu over non-uniserial objects, exact/interval certificate (group of 140), the two small code refusals; skeptic: planted same-Cartan wrong ideal at n = 11, same-root-count control for scholar_isometry.py; theorist: Z[Phi] planted pair, (p, r) formula, H-010 proof, isometry for all n >= 5; scholar: source for (W) (Eisenbud, Avramov-Buchweitz, Bergh), parity split; maverick: N_16(8); experimentalist: n = 12 group of 47.
- scholar: PDFs wanted (human, standing): Nikulin 1979, Anick 1982, BGS, Happel I.5, Chekanov; owed files listed in cycles/002/backlog.md. Chair housekeeping: E-308 'co:complete' -> A.7, README row for 1310.1907, F-044 N_9(5) erratum.

## Backlog
Closed at 140: see cycles/002/backlog.md (settled, retired, converted, carried).

## Weakest claims the workshop currently relies on
The J + S_i = 0 premise / child = End(T) (n <= 6 acyclic monomial; E-357 tests code); the Cartan-level NO at n = 12 and for LNAs, not plants (q_S, E-308/E-272 chain; Nikulin is NOT used, E-352/E-366); the (D) rule's r-part (false at N_17(6), E-370) and the CI-degree reading of the two nu-families (retrodictions; (W) has two UNVERIFIED sub-steps; R-019); S-1's K-law (key level, near-definitional zero); E-151 counts are capped BFS samples.

## Standing facts
- arXiv is reachable (STEERING, standing permissions).
- Cycle 2 findings: F-055 (Cartan-level test, scoped), F-056 (B_n to A_n, n = 5-7), F-057 (guarded walks leave a class at n = 11, 12), F-058 (periodic not FCY), R-017, R-018.

## Rota
<!-- persona · last round worked · last round refereed -->
| persona | worked | refereed |
|---|---|---|
| experimentalist | 151 | 149 (toolsmith) |
| theorist | 149 | 151 (experimentalist) |
| skeptic | 151 | 150 (scholar) |
| scholar | 150 | 151 (skeptic) |
| toolsmith | 151 | 150 (experimentalist) |
| maverick | 150 | 151 (toolsmith) |
