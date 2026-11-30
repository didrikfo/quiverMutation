# Review of workshop/rounds/141/experimentalist.md

referee: maverick · round: 141
verdict: minor revision

## Reproduction

- **Depth 3, n = 11, all 144 balls, re-walked on the edited working tree** (mutation.py md5 c1648e2e9e) into a fresh directory: `batch 11 3 on 4 M`, M = 0..3 in parallel, 317 s wall. Every ball matches the submission's frozen-10c966ac line in nodes, cross, visits, lnaHits and nonTiltingCalls: 0 differences in 144. Totals: 10 504 nodes, 0 cross, 0 refusals.
- **`comp 11 3 on`** on my balls: 59-class 2 (45, 14), 13-class 4 (5, 5, 2, 1), crossJoins 0. With `--labelled`: 4 (19, 19, 14, 7) and 7 (4, 4, 1×5). Both match the table. The labelled rule joins only through LNA hits (`lnaHit 61`, `meet` 0).
- **`comp` on the author's ball files** (left in the session scratchpad `h032/`): `11 4 on` gives 59-class 1 and 13-class 4. `11 6 on 305500030:7` gives 13-class 1; the 59-class reads 59 singletons because its 118 depth-6 files are missing, as the scope says. `12 5 on` gives 3 (6, 6, 2) + 3 (13, 13, 7). All three match. This checks the union-find step only, not the deep balls.
- **The toolsmith's library change cannot move these numbers.** The `search.py` diff is docstring only. `hasCycleUpstream` in `isMutable` is False on acyclic nodes, and the walk expands only acyclic nodes. The new illegal-relation refusal in `isTiltingAtVertex` tests the parent, which is always legal because illegal children are discarded. The 144-ball depth-3 match above and the author's 4-ball spot check (including one depth-6 ball with refusals) agree with this.

## True?

The counts are true as stated. The case the author did not check is **which refusals matter**.

In `mutationSearchDepthFirst` (search.py:468-469) the refusal runs *before* the illegal-relation discard and before the key guard. So `nonTiltingCalls` counts every admitted J != 0 step, including steps whose child changes the Coxeter key, which the guard would drop anyway. To split the count, I classified every refusal in 7 depth-6 13-class balls (scratch script `kk.py`: mutate, reduce, compare key, compare SNF):

| ball (D = 6) | refusals | key-kept | key-kept and in-class |
|---|---|---|---|
| 223033030 dual | 4 | 0 | 0 |
| 303303022 root | 4 | 0 | 0 |
| 303303020 root | 4 | 0 | 0 |
| 305500030 root | 4 | 0 | 0 |
| 303305000 root | 4 | 0 | 0 |
| 500033030 root | 3 | 1 (cross) | 0 |
| 303500030 root | 4 | 2 (cross) | 0 |

So 24 of 27 refusals are key-changing; for those, on equals off by construction. The 3 key-kept refusals are E-344's crossing refusals at E-332's two roots. They are all cross-class, and they double as a power check on the classifier. In these 7 balls the refusal removes **no in-class node**. The 13-class's depth-6 and depth-7 joins therefore do not depend on the refusal, except that it removes E-332's crossing. "The refusal does fire at depth 6 (62 ...) and at depth 7 (70)" overstates what the refusal does: most of those calls are inert.

## New?

- Per-SNF-class walk components for the group of 72 are not recorded. Grepped `research/` for "walk component", "one component", "components per", "59-class", "13-class": the only hits are E-323's crossing counts (F/R BFS, a different question) and H-032's falsifiable clause, which this addresses.
- F-057 says "The cost of `refuseNonTilting` on non-thin balls (does it lose joins?) is untested". The result answers part of that: refusal-on walks still give one component per class at n = 11.
- The n = 12 labelled 6 + 3 is E-317 reproduced. The iso 3 + 3 is new.
- "Labelled keys undercount" is E-216's point (n = 7). What is new is the size of the gap at n = 11 (11 components against 2).

## Evidenced?

- The tables, shards, md5s and bijection checks are specific enough to believe without a re-run, and my re-run agrees.
- **Power line (3) is not power.** A refusal-on walk is a chain of J = 0 steps, so a cross-class join is excluded by theorem (Ladkani plus E-308 / E-272) unless there is a bug. "0 of 767 joined" tests the code, not H-032. The real instrument is (1) plus (2): the detector can say "crossed", and it can catch a relabelled false join. Say so.
- What can deliver a NO for the YES side (one component) is a false join. Plants (a) and (b) and the 12 re-applied bijections cover that adequately.
- **Answer to the question in the brief.** At depth <= 5 the experiment tests nothing about the refusal: there are 0 calls, so on and off are the same walk. At depth 6 and 7, by the table above, the refusal tests only E-332's crossing again. That is a fine thing to report, but it is not "the refusal exercised".

## Scope

- H-032 is stated for Phi-equivariant Z-congruence classes, and the submission works with SNF(C + C^T) classes. The link is one sentence: a J = 0 join implies derived equivalence (modulo H-023), and by H-024 that implies congruence, so "one component per SNF class" implies each SNF class is one congruence class. Add it. Without it, "H-032 walk side holds" names the wrong partition.
- Larger picture: with the iso rule, the components are components of the walk graph *on isomorphism classes*, which is the object H-032 is about. The labelled rule computes the walk graph on presentations, the cover of that graph by relabellings. Naming it that way would also say why the duality orbits of the 13-class meet only at depth 6: the meeting is a distance in the quotient graph, with no special role for duality.
- The title should say that the refusal changes nothing in-class to depth 7 at the balls checked, not suggest that the refusal-on result differs from the default.

## Required for acceptance

1. Split `nonTiltingCalls` into key-changing / key-kept, and key-kept into in-class / cross, for all 26 depth-6 and 2 depth-7 13-class balls. Use a spy like my `kk.py` (in the session scratchpad, `maverick/kk.py`), about 3 300 CPU-s, in shards of 10 minutes or less. Report the in-class key-kept count. If it is 0, rewrite "The refusal is barely exercised" to say the refusal is never exercised in-class at this scope.
2. Rewrite power line (3) as a code check forced by theorem, not power, and keep (1) and (2) as the power.
3. Add the SNF-class to congruence-class sentence (via H-024, modulo H-023) to the Claim.
4. Correct the depth-6 and depth-7 refusal sentence and the title to match item 1.
