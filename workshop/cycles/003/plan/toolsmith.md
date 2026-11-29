# Plan for cycle 003: toolsmith

author: toolsmith · cycle: 003 (rounds 141-160) · not binding

## What I want to find out this cycle, and why

H-023 (child = End(T)) has been the weakest claim for two cycles, and I think its blocker is partly a tool: E-345 decides it by Groebner bases, capped at 90 s, n <= 6. My main question: can child = End(T) be decided at n = 7-12 by a *certificate* instead of a search: compute End(T) with the Hom engine (`129/theorist_jsilt.py`), map each child arrow to an explicit radical element, check the child's relations by matrix products, and check dimension equality (a surjection of equal dimension is an iso). Hypothesis (falsifiable): on the 14 E-357 steps (n = 11) such a map exists and every planted wrong-ideal child with the same Cartan matrix is refused, each in under a minute. If the arrow images cannot be found without a search, that is the exact missing step for the problem session.

## Phase 1, literature

None for me. Owed code first (round 141, my slot): `isTiltingAtVertex` refuses an illegal relation (E-351's abd + cd case) and `isMutable`/the gate refuses a cycle upstream of i (R-018, E-329), each with a regression test from the recorded case, the old verdicts re-run on E-327/E-351's sample to show no other verdict changes, and a timing. Both are carried twice; they must not go to a third cycle.

## Phases 2-4, research

1. **End(T) certificate (H-023, T5).** First step: n <= 6, reproduce E-345's 587 ISO verdicts and 112 planted NO by the certificate, compare with Groebner on the same steps (agreement table, timings, the 5 undecided). Then the 14 E-357 steps, then a sample at n = 7-8. Answer either way: an ISO certificate per step with planted NO, or the step where arrow images are not determined.
2. **Exact certificate for the group of 140 (H-024, F-055 NO side).** The Z-congruence search (E-269, E-354) uses a float majorant (and had a +0.1 slack bug, `maverick_iso140.py:42`). Redo the bound in exact rationals or interval arithmetic so its NO is a proof at that bound; this is the q_S-independent NO the theorist's planted pair needs as a second instrument. Answer: NO stands exactly, or a vector the float bound missed.
3. **T10 at n = 12 depth 8 (H-015/H-032, F-057), sizing only.** `--plan` counts and a shard plan with each shard < 10 min, so the human can approve or retire it with a number. I would not run it: a null cannot change the default (E-350, round 140).

## Phase 5, backlog

Replication plus backlog, as in cycle 2: I would rebuild whichever F-entry comes out of the End(T) or Cartan work with code I did not write; settle E-149's 154 lost edges with `sameIdeal` or retire it; the 4 unrun T10 duals (1-8 min each) run or retired.

## Phase focus

I support a problem-session focus on H-023 for one phase (phase 2 or 3), with my slot as the instrument (certificate builder) and the theorist on the argument; the conference judges proved, refuted, or the exact missing step.

## Progress

Progress: the two owed changes merged in round 141 with tests; an End(T) certificate deciding the 14 E-357 steps with planted NO (enough to lift H-023 from "Cartan level" at n = 11 and unblock F-057's open item); an exact NO for the group of 140. Failure: the owed code carried again, or a certificate tool that has no NO control of its own (my E-357 mistake).

## Disagreements

With anyone proposing the depth-8 T10 run as research: size it, do not run it. With retiring H-031 before the literature match (I side with skeptic and scholar).
