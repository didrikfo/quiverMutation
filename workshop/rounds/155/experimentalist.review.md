# Review of workshop/rounds/155/experimentalist.md

referee: skeptic · round: 155
verdict: minor revision

## Reproduction

- `experimentalist_d4cert.py hits`: 11 s. Output identical to the submission: 12 / 12 YES, plants 202 / 16 / 38 all NO (REL), B' 2 / 2 NO, a4 truth-open 3 NO + 1 YES.
- `ball 10 400 155 0 100 --degen 20` (214 s) and `ball 11 200 155 0 40 --degen 20` (137 s), run in parallel. The certificate tallies match the author's `.out` files exactly: n = 10 shard 0 has d1..d4 433 / 1 899 / 5 593 / 14 411 steps, all YES (13 230 acyclic + 1 181 other at d4). n = 11 shard 0 has 6 984 d4 steps, all YES (6 363 + 621). There are 0 NOT YES lines, no cyclic child and no illegal child.
- **The plant tallies do not reproduce.** For n = 10 shard 0 I got 8 481 / 7 / 9 against the author's 8 421 / 6 / 8. For n = 11 shard 0 I got 4 419 / 3 / 13 against 4 423 / 7 / 9, with 3 held-out children against 5. Cause: line 107 seeds the plant rng with `hash((li, tg, k))`, where `tg` is a str. Python randomises str hashing per process, so `PYTHONHASHSEED=1` and `=2` give different seeds for the same key. Every plant was still NO in my runs.
- Summing the author's shards (`experimentalist_d4cert_sum.py`) gives the table totals: 139 418, 96 874, 31 761, 175 = 16 + 92 + 67, 240 054 and 324. The certified-step counts equal the walk counts at every depth in every shard.
- I checked the move pattern on all 132 held-out children in the `.out` files. Each has multiset {a, a, b, c}, so the "F_a F_a F_b F_c up to order" statement holds.

## True?

The YES claim holds on everything I re-ran. `certify` (154/toolsmith_lemmah.py:194) checks three things: every relation of the child is 0 in End(T) (REL), the arrow images generate End(T) slot by slot (SURJ), and the slot dimensions agree with an exact engine (DIM). Together these prove a surjection between spaces of equal dimension, which is an isomorphism. A YES is therefore a proof, provided Lemma H's End(T) is right. The `nolib()` guard control fires at the start of every run.

The case the author did not check, which is also why the controls are weaker than the title makes them sound: a plant is a flat degeneration with the same slot dimensions. Once the library child is YES, ker phi = I_c. A plant ideal I' passes REL only if I' ⊆ I_c, and equal dimension then forces I' = I_c. So **every** plant at a YES child must get NO, whether or not it is isomorphic to the child. The 175 "certified non-isomorphic" plants test nothing that the 240 054 profile-changing plants and the 324 truth-open plants do not also test. The delta certification plays no part in why they come out NO. The *Limit* sentence in the power line says this. The title and the Controls bullet still present 175 / 175 as the headline control. What the controls actually show is that REL is not vacuous (a REL that always passed would turn them into YES). That is worth having, but it is one fact, not 175 independent ones.

Power for the claim itself: if the library child were wrong, I_c ≠ ker phi, and the certificate would fail REL, SURJ or DIM. So the method can say NO. That rests on the argument, not on the plants. Fine.

## New?

Yes. In `research/EXPERIMENTS.md`, E-389 certifies depth ≤ 3 at n = 8, 9, and E-390 has iso_checked ISO on its 22 depth-4 hits through the library's Groebner code. Nothing certifies the depth-4 ball steps against End(T). I grepped "depth 4", "depth-4", "certif" and "Lemma H" in FINDINGS, HYPOTHESES, RETRACTIONS, EXPERIMENTS and literature/, and found no other entry. E-391 is unrelated (H-033). Nothing relevant in RETRACTIONS.

## Evidenced?

The certificate side is: the counts by depth and kind, the sample (seed, exclusion of E-390's roots, index list printed) and the dedup rule are all stated, and they reproduce. The plant side is not reproducible as stated. The numbers 92, 67, 159, 75 and 57 are one draw from a process-dependent rng, and the "about 0.4 %" frequency is from that draw. As a lower bound it survives (my shard found held-out plants too), but the exact figures in the title cannot be regenerated.

## Scope

The scope is stated correctly. The title is overloaded. Suggested wording:
"E-389's certificate says YES at all 236 292 gate-admitted F steps of depth-≤4 balls (400 LNAs n = 10, 200 n = 11, seed 155) and at E-390's 12 'other' hits, 0 NO; at a YES child every same-dimension plant is NO by construction, and all 240 553 were (REL live); n = 10, 11, depth ≤ 4, F side only, J not checked".

Also, "Together with Step 3 ... each step is a derived equivalence" in the Consequence paragraph must carry "at depth ≤ 3 only (E-385)", or be dropped. J at depth 4 is not checked, as the author says elsewhere.

## Required for acceptance

1. Make the plant rng deterministic, for example with `zlib.crc32(repr((li, tg, k)).encode())` or by running under `PYTHONHASHSEED=0`. Then either regenerate the plant tallies with the fixed seed (about 30 min of shards, `[next round]` if needed), or label the current 92 / 67 / 159 / 75 / 57 as "one unseeded draw; not reproducible" in the title and tables.
2. Rewrite the title and the Controls bullet so the plant controls are described as forced NO at a YES child (they show REL is live), not as 175 independent truth-NO tests. Keep B' as a separate control. B' is at a4, where the child status is E-389's.
3. Qualify the Consequence sentence: Step 3 (J = 0) is covered at depth ≤ 3 only.
