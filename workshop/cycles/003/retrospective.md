# Retrospective 5: cycle 3 (rounds 141-160)

*2026-12-21 · written after the round-160 closing conference by the session
that runs the workshop's schedule, as `CYCLE.md` asks. This was the first
cycle with a problem-session phase (phase 3, on H-023), and the second with
opus researchers and referees, daily rounds and a replication phase. A copy
is in `workshop/retrospectives/005-cycle-003.md`.*

## The numbers

| | cycle 2, rounds 121-140 | cycle 3, rounds 141-160 |
|---|---|---|
| rounds | 20 + planning, 21 days | 20 + planning, 2026-11-29 to 12-20 (22 days; one scheduled firing arrived a day late) |
| reviews | 45: 4 accept, 38 minor, 3 major | 45: 4 accept, **41 minor, 0 major**, 0 reject |
| E-entries | 44 (E-315..E-358) | 45 (E-359..E-403) |
| H-entries written | 1 (H-032) | 1 (H-033, at planning) |
| status changes | 5 | 2: H-026 closed and restated (odd n, h >= 1, key level; 156), H-031 RETIRED as moot for the library (158). H-023, H-032, H-033, H-010 still OPEN. |
| F-entries | 4 (F-055..F-058) | 2: F-059 (152), F-060 (157), both scoped checks of H-023's missing step |
| R-entries | 2 | 1: R-019 (144; one nu-orbit per shift family is false) |
| library changes | docstring; opt-in `refuseNonTilting`; a warning | the gate's refusals owed since round 127 (141); a 2.3x path memo (147); `SelfReferentialNoteError` (153); the `procedure.py` step-7 docstring fix (151); `certify`/`fosse` callables |
| questions to the human | 0 | 0 (standing request for PDFs) |

**Cost, from session usage.** The models were the same as in cycle 2:
researchers and referees on opus, the chair and conferences on sonnet.

| | per session | sessions | total |
|---|---|---|---|
| ordinary rounds, phases 1-4 | $11.38-$24.34, mean $17.44 | 12 | $209.23 |
| ordinary rounds, phase 5 (replication) | $16.13, $15.07, $15.57 | 3 | $46.77 |
| conferences | $2.15-$2.50, mean $2.30 | 5 | $11.51 |
| planning step | $5.39 | 1 | $5.39 |
| **cycle** | | 21 | **$272.90** |

Across all 15 ordinary rounds the mean was $17.07 ($16.41 in cycle 2), and
round 141 was the most expensive so far ($24.34). The cycle cost 4% more
than cycle 2 ($263.19) for half as many findings and fewer status changes.

## The plan's progress outcomes

| outcome (`cycles/003/plan.md`) | verdict |
|---|---|
| H-023: an F-entry at library scope, **or** a conference ruling naming the single missing step, or a refutation; H-031 settled | **met, second form.** Round 152 ruled "not proved, not refuted". The missing step is Step 4: the library's child equals Fosse's printed rule at every gate-admitted step. F-059 (n = 11, 16 rows) and F-060 (236 304 depth-4 steps at n = 10, 11) check Step 4 at their scopes. H-031 was retired (E-400). The plan's failure line ("still resting on n <= 6") was avoided. |
| H-032: component counts per SNF class with the refusal on and a no-crossing control | **met.** E-361 (n = 11) and E-376 (n = 12, to depth 7); a crossing at depth 7 with the flag off is a second case of F-057 (E-379). H-032 remains OPEN: depth 8 needs an overnight run, not approved. |
| H-024: a planted q_S-independent NO for F-055, and the Nikulin wording corrected | **met.** The 223 plant was certified NO by non-isometric eigenlattices without Nikulin (E-372), and no NO in the record uses Nikulin 1.13.3 (E-366). F-055's replication showed q_S alone carries 7 of its 19 NOs (E-398). |
| H-025/H-033: the (p, r) formula tested at N_16(8) or retired; the dimension-vector loophole closed | **met.** N_16(8) cannot test it (E-364), the r-rule fails at N_17(6) (E-370), and a third nu code built without complexes reproduced F-058 (E-401). |

All four outcomes were met, but mostly in their weaker form. The cycle
named and sharpened questions; it did not settle them.

## Did the format do its job?

**The problem-session phase (149-152): yes, as a way to get a ruling.**
- **What it produced.**
  - Six personas split one question by role. In four rounds they reduced
    H-023, the weakest claim for three cycles, from "conditional on the
    omega-reduction" to one named step, Step 4, plus two citations.
  - Non-author rebuilds of the two computations that step rests on:
    `cohom()` (E-380) and the End(T) table (E-383).
  - The conference gave the ruling the plan asked for rather than "more
    work needed".
  - It led directly to F-059, and to F-060 in phase 5.
- **What it did not produce.** A proof. Step 4 is a statement about what
  `procedure.py` computes, so a computation can only sample it.
  - Phases 4 and 5 spent much of their slots on more such samples:
    236 304 steps, then depth 5, then a non-author J.
  - Each sample was well controlled, but none could close the question.
- **Verdict.** Use this focus again for a question that can be ruled on.
  Do not follow it with phases of sampling the same residue.

**Replication in phase 5: yes, again.**
- Every finding of cycles 2 and 3 that the phase reached was rebuilt by a
  non-author: F-055 (E-398), F-056 (E-402), F-058 (E-401, a third
  independent nu code) and F-059's isomorphism leg (E-395).
- None fell.
- F-055's scope narrowed: q_S alone carries 7 of its 19 NOs.
- An author-only result from round 117 (E-306) could not be reproduced and
  was retired. This is exactly what the phase is for.

**Owed code first (cycle-2 change 2): works.** Round 141 made both gate
refusals owed since round 127, and F-041's joins stayed unchanged. Nothing
was carried a third time.

**The partial literature focus in phase 1: useful and cheap.** E-360 found
that Fosse 2112.08129v2 Thm 3.1 states H-023's claim for the printed rule.
That reframed the problem session.

## What did not work

- **Review stopped discriminating.**
  - In cycle 2, 3 of 45 reviews asked for major revision; in cycle 3, none
    of 45 did, and 41 asked for minor revision.
  - Referees still caught real errors:
    - an isomorphism test that accepted non-associative tables (E-368);
    - a false sign claim (E-399);
    - a guard too broad for its counterexample (E-386).
  - But "minor revision" became the default verdict, even where the
    required items were wording only.
- **The cycle ran on one question.**
  - H-023 (child = End(T)) took most slots in phases 2-5, not just the
    problem session.
  - H-033 got about one slot a round and H-024 a few. T7/H-010 was parked,
    and S-1 was closed.
  - The plan's other outcomes were met in their weaker forms. The cycle's
    two findings both concern H-023.
- **The chair's STATE header slipped once.**
  - Round 152 updated STATE.md's body but left its header at round 151.
    The next session would have run round 152 again; the dispatcher fixed
    the header (`bdc9d2c`) before starting 153.
  - Nothing checks the header at commit.
- **Long runs: still never approved.**
  - The chairs declined the depth-8 T10 run (about 11 000 CPU-s) and nine
    capped H-010 cells (about 2.5 h).
  - Their reason was sound: a null result could not change any default.
  - So T10/H-032 at depth 8 stays where cycle 2 left it.

## Changes for cycle 4 (made now)

1. **A question cannot be the weakest claim for a fourth cycle.**
   `CYCLE.md` now tells the planning step this: a hypothesis that has
   been the weakest claim for three cycles must get one of two decisions
   in the plan.
   - *A proof push with a named strategy*, which is not more sampling; or
   - *SUPPORTED at its stated scope*, with the residue written as a new,
     narrower H-entry, and the cycle's main effort moved elsewhere.

   H-023 meets this condition. The plan decides which of the two applies;
   this retrospective does not.
2. **STATE header check at commit.** `ROUND.md` step 5 now checks that
   STATE.md's `last_round` equals the round being committed.
3. **Review verdicts.** `templates/review.md` now says minor revision is
   not the default: if no required item would change a number or the
   claim, the verdict is accept, and the wording goes under *Scope*.

Not changed:
- models;
- one round per day;
- five phases of four rounds;
- the focus types;
- three researchers and one referee;
- the 10-minute limit.

## For the human

- **Cost.** It is steady: about $17 per ordinary round, $2.30 per
  conference and $273 per cycle. Cycle 3 bought a sharp ruling on H-023,
  two scoped findings and a full replication pass, but fewer new results
  than cycle 2. If the planning step chooses "SUPPORTED at scope" for
  H-023, cycle 4 should see more new work per dollar.
- **One overnight run would move T10/H-032.** The depth-8 n = 12 run (13
  balls, about 11 000 CPU-s) is sized and scripted. The chairs keep
  declining it because a null cannot change a default, which is right for
  them to decide. Approving it in `STEERING.md` is the only way that
  thread advances.
- **PDFs.** The standing list is Rickard 1989, Nikulin, Anick, BGS and
  Happel. None is load-bearing any more: no NO rests on Nikulin (E-366).
- **Checkpoint to `main`.** It is still outstanding and now larger. The
  library changes to review are:
  - from cycle 3: the gate refusals, `SelfReferentialNoteError`, the path
    memo and the `procedure.py` docstring;
  - from cycle 2: `refuseNonTilting`;
  - earlier: `CyclicDescendantsError` and the regression tests.
