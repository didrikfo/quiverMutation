# Plan for cycle 003: experimentalist

author: experimentalist · cycle: 003 (rounds 141-160) · not binding

## What I want to find out this cycle, and why

F-057 shows that guarded walks cross SNF(S) classes, but only through non-tilting J != 0 steps. The other half of H-032 has never been tested. With those steps removed (`refuseNonTilting=True`), is each SNF class of a key group one walk component? The test cases are the n = 11 group of 72 (13 + 59) and the n = 12 group of 47 (14 + 33; 6 + 3 census orbits, E-317). If walks join census orbits, they find derived equivalences the census lacks. If an SNF class stays split at every depth that fits, then it holds two candidate derived classes and needs an invariant finer than SNF(S). Either answer restates H-032 for tilting walks. Second: S-1 at n = 17, h >= 4 (H-026), the prediction logged since round 135.

## Phase 1 (research; owed code first)

- Toolsmith's slot: the two owed refusals (E-351, R-018), as CYCLE.md requires. They do not block my work.
- My first step: one root per census orbit at n = 12 (9 roots). Run a tilting-only guarded F/R ball and size it with a small depth first. Table which census orbits each ball reaches, by depth, and print nodes, steps and seconds. Then do the same at n = 11 for the 13-class (7 duality orbits, E-323).

## Phases 2-4, research

1. **H-032, tilting-walk form (main).** Go to the deepest depth that fits in 10 minutes per shard, and give the union of components per SNF class at each depth.
   - It answers YES if every class becomes one component.
   - It answers NO if a split is stable across 2 or more added depths. Then I hand the pair to the theorist and skeptic for an invariant.
   - A capped ball is reported as "undecided", never as "separate".
   - Control: an SNF-crossing pair must never be joined (F-057 hits at refuse = on, 0 expected).
2. **S-1 / H-026 at n = 17, h >= 4.** Use the int64 Faddeev key from `rounds/138` and re-key the hits exactly.
   - Size it with `--plan`. If one class fits in 10-minute shards, run h = 4, 5, 6 against K0 = min(h, n-4-h).
   - If it does not fit, put a sized overnight proposal in `OVERNIGHT.md` with the human, or retire it in phase 5. It is not carried a second time.
3. **H-023 experiments, if a problem session is held.** Child vs End(T) beyond E-345's scope: n = 7 acyclic, then cyclic children, with a planted wrong-ideal control (skeptic's). This is the counterexample-search slot, not the proof.

## Phase focus I would argue for

- **Phase 3: problem session on H-023.** It has been the weakest claim for two cycles (retrospective 4), and my slot there is item 3.
- **Phase 5: replication.** I would rebuild F-057(b) at n = 12 with my own code (my notebook's item 1, never done) and whatever this cycle's H-032 result becomes.
- **T7 (H-010).** The 9 cells capped at 560 s need a 1500 s cap, which the 10-minute limit does not allow. Retire the cells in the phase-5 closing unless the human approves the run. The theorist's proof is the real route.

## Progress

- **Progress:** an E-entry, then an F-entry or a status change on H-032. For example: "inside the n = 12 group of 47, tilting-only walks to depth d give exactly k components per SNF class", with the census-orbit table and the refuse = on crossing control at 0.
- Also progress: S-1 at n = 17 either decided against its prediction or retired with a sized reason.
- **Failure:** balls too thin to join any two census orbits at the depths that fit. That repeats E-317's "no power" at greater depth.

## Disagreements

- The toolsmith and the skeptic said a deep null cannot change the `refuseNonTilting` default. I agree, but here walks are used as the YES instrument (joining orbits), so depth does buy power.
