# Cycles and phases

The workshop's rounds are grouped into **cycles**. A cycle is a planning step,
five **phases** of four rounds each (three ordinary rounds and a conference),
and a cycle retrospective. A phase may have a **focus** that changes what
the chair assigns and what the conference is about; since cycle 2 the
default is plain research, and only the planning step gives a phase (or part
of one, or some personas) a focus. This file is the procedure
for the parts that are not a plain round; `ROUND.md` says where a round uses
it. Introduced by retrospective 2 (`retrospectives/002-rounds-045-100.md`);
every part of it is meant to be changed by a cycle retrospective.

```
planning step ── phase 1 ── phase 2 ── phase 3 ── phase 4 ── phase 5 ── cycle retrospective
 (not a round)   3 + conf    3 + conf   3 + conf   3 + conf   3 + conf   (not a round)
                 focus: research unless the cycle plan says otherwise
```

Cycle 1 (rounds 101-120) ran with fixed focuses (literature, research x 3,
backlog); its retrospective (`cycles/001/retrospective.md`) found both
special phases useful, the literature one largely as a catch-up, and the
human's plan of 2026-11-03 made plain research the default. Cycle 2
(rounds 121-140) ran research phases with a literature part in phase 1 and
backlog and replication in phase 5; its retrospective
(`cycles/002/retrospective.md`) made *replication* and *problem session*
named focuses and put owed code first.

## Where a round is in its cycle

`config.yaml` has a `cycle:` block: `first_round` of cycle 1, `rounds_per_phase`
and the list of `phases` (their default focus, in order). The cycle's
`plan.md`, section *Phase focus*, overrides it for a phase, part of a phase,
or named personas; the round chair reads that section. For round `r`:

* cycle `c = (r - first_round) // (rounds_per_phase * len(phases)) + 1`;
* position `k = (r - first_round) % (rounds_per_phase * len(phases))`;
* phase `p = k // rounds_per_phase + 1`, focus `phases[p - 1]`;
* the round is the phase's conference when `(k + 1) % rounds_per_phase == 0`
  (with the default numbers this is the same as "a multiple of
  `conference_every`").

`STATE.md` says the same in its header (`cycle`, `phase`, `focus`), so a persona
need not compute it. The cycle's files live in `workshop/cycles/CCC/`
(three digits): `plan.md`, one `plan/<persona>.md` per persona,
`phase-P.md` (the chair's short summary written at each phase's conference),
and `retrospective.md`.

## Planning step (before the first round of a cycle)

A separate session, started by the dispatcher when `STATE.md` says
`next_round_kind: planning`. It does no research and runs nothing longer
than a grep.

1. Set up as in `ROUND.md` step 0 (branch, merge `main`, `STEERING.md`, pause
   switch). Make `workshop/cycles/CCC/plan/`.
2. Brief every persona in the roster at once, in parallel,
   `model: <models.researcher>`:

   > You are **<Name>**; your persona is in `workshop/personas/<id>.md`. The
   > workshop is planning cycle CCC: rounds AAA-BBB, five phases of four rounds
   > (research by default; a phase or part of one may be given a literature,
   > backlog or other focus by this plan; see `workshop/CYCLE.md`). Read your notebook, `workshop/STATE.md`,
   > `workshop/STEERING.md`, the last cycle's `retrospective.md` (or
   > `workshop/retrospectives/` for the latest), and grep `research/` for what
   > you need. Write `workshop/cycles/CCC/plan/<id>.md` in the shape of
   > `workshop/templates/plan.md`, at most 40 lines. It is a loose plan, not a
   > commitment: what you would like to find out this cycle and why; the
   > two or three questions you would work on and the hypothesis each bears
   > on; whether any phase or part of one should have a focus (literature
   > reading on a named question, a backlog sweep, a proof push, ...) and
   > why; and what result by the end of the cycle you would call
   > progress. Do not run
   > anything and edit no other file. Reply with your main question in one
   > line.

3. The chair writes `workshop/cycles/CCC/plan.md` (at most 80 lines):
   * **Questions of the cycle.** Every question the plans propose to work on
     is tied to an H-entry. If one has none, the chair writes it now in
     `research/HYPOTHESES.md` (next free number, falsifiable statement, status
     `OPEN` or `SUPPORTED` with pointers, `· *workshop cycle CCC planning*` in the
     date line). A thread in `STATE.md` must name its H-entry.
   * **Phase focus**: for each phase, `research` (the default) or a focus
     (`literature`, `backlog`, or another one described in a line), and for
     which rounds or personas. Decide it from the plans; do not add a focus
     the plans do not argue for. Cycle 1's retrospective found a backlog
     sweep near the end of a cycle closed long-pending items that nothing
     else closed; cycle 2's found that a replication part in the last phase
     rebuilt every F-entry cheaply and sharpened each one's scope; consider
     both whenever the cycle is likely to write F-entries. A question that
     has been the weakest claim for a whole cycle is a candidate for a
     problem-session phase.
   * **No fourth cycle as the weakest claim.** A hypothesis that has been
     the weakest claim for three cycles gets one of two decisions in
     `plan.md`: a *proof push* with a named strategy (not more sampling of
     the same residue), or *SUPPORTED at its stated scope*, with the residue
     written as a new, narrower H-entry and the cycle's main effort moved
     elsewhere (cycle 3's retrospective).
   * **Owed code first.** Every library or docstring change the last
     cycle's closing backlog carried is scheduled in the first ordinary
     round of phase 1 (the toolsmith's slot unless the plan says who). A
     change carried twice is never carried a third time: the conference
     chair of that phase makes it or declines it with a reason recorded in
     `research/`.
   * **Loose agenda**: ranked threads, owners, first questions. Not
     binding: phase conferences change it.
   * **Reading list**, if any phase or persona has a literature focus.
   * **What would count as progress** by the end of the cycle (two to four
     concrete outcomes, e.g. "F-entry for X written, or the blocking check
     named").
   * Where the personas disagree.
4. Rewrite `STATE.md` for the cycle (header `cycle`, `phase: 1`,
   `focus:` as the plan says, `next_round_kind: ordinary`), with the threads of the
   plan. Add a DIGEST entry `## Cycle CCC planning -- <date>` (at most 15
   lines), ending with one bold line inviting the human to edit `plan.md` or
   `STEERING.md` if they want the cycle to go differently. Commit and push as
   in `ROUND.md` step 5.

## Phase focus: what changes in a round

### Literature (when the plan gives it)

* **Call.** Every assignment with this focus is literature work on an open thread: find
  papers (arXiv search and reading, `research/literature/`), and check
  against them an open hypothesis, an inconclusive or "no power" experiment,
  a claim marked UNVERIFIED, or a term the project coined. In a whole
  literature phase the scholar works every round and the other two slots go
  to personas whose threads have the most unchecked claims, with no breadth
  or suggested-question slot; a partial focus applies to the rounds or
  personas the plan names.
* **Work.** Computation only to check a published statement against the
  repo (reproduce a paper's example, test a stated theorem on small cases).
  A submission of kind `literature` lists what was searched (queries,
  identifiers), what was read and in which version, and for each claim
  checked: *supported by*, *contradicted by*, *not addressed*, with the exact
  theorem number matched in the source. A new paper summary goes in the
  submission for the chair to promote to `research/literature/`.
* **Review.** The referee checks the cited statements against the source
  (the LaTeX, if fetched) and its hypotheses against the case here.
* **Conference.** Positions answer: what did the literature change for my
  thread; what is now known to be known; what the next phase should not do
  because it is published. The ledger also covers literature results.

### Research (the default)

Rounds run as `ROUND.md` describes, with the breadth slot and the
suggested-question slot. The cycle plan's loose agenda is the starting
agenda of phase 1; each conference re-proposes it.

### Backlog (when the plan gives it)

The research backlog, not the code backlog.

* **First round of the phase.** Before the call, the chair writes the
  backlog list in `workshop/cycles/CCC/backlog.md`: every open item from the
  `STATE.md` threads, *Awaiting revision*, *Requests between personas*,
  "open:" points of the cycle's E-entries, claims marked UNVERIFIED,
  overnight proposals never decided, and pending consequences for library
  code or docstrings. One line each: item, source identifier, what would
  close it. Rank by what it would settle.
* **Call.** Each assignment takes one or more backlog items and must end
  with each item **settled** (answered, with evidence), **retired** (not
  worth doing, with the reason), or **converted** (it is really a new
  question: written as a proposed H-entry for the next cycle). A backlog
  assignment that only narrows an item is a failure to report as such.
* **Consequences.** A pending consequence for library code or a docstring
  is done in this phase or explicitly declined with a reason; it does not
  carry over silently.

### Replication (when the plan gives it)

* **Call.** Each assignment takes one result of the cycle (an F-entry, an
  author-only E-entry, a result a conference relies on) and rebuilds it by a
  persona who did not write it, with code written for the purpose (not the
  author's scripts; shared library functions are allowed and named). Prefer
  the results the next cycle will build on.
* **Work.** The submission states, for each rebuilt claim: *reproduced*,
  *reproduced at a narrower scope* (say which), or *not reproduced*, with
  the numbers side by side and any input the rebuild still takes from the
  original (a citation, a pickle, an enumeration).
* **Consequences.** A narrower scope changes the F-entry's title or open
  point in the same round; *not reproduced* goes to the conference as an
  R-candidate.

### Problem session (when the plan gives it)

* **Call.** Every slot works on one question, named by its H-entry. The
  call splits it: which step of the argument, which lemma, which experiment
  or counterexample search each persona takes, so that no two slots do the
  same thing. The breadth and suggested-question slots are suspended.
* **Conference.** It decides one of: *proved* (written as an F-entry at its
  scope), *refuted*, or *the exact missing step* (one statement, written as
  an H-entry if it is not one already). "More work needed" is not an
  outcome.

### The cycle's last conference (always)

Whatever the focuses, the conference of the last phase closes the cycle:
the ledger covers the whole cycle, not just the phase (every hypothesis the
cycle worked on gets a decision), and the chair marks every open item in
`STATE.md` (threads' open points, requests, UNVERIFIED citations, undecided
overnight proposals, pending consequences for code or docstrings) as
settled, retired, converted, or carried over with the reason, in
`workshop/cycles/CCC/backlog.md`. If there was a backlog phase, its list is
the starting point.

## Phase summary (at each conference)

The conference chair writes `workshop/cycles/CCC/phase-P.md` (at most 40
lines): what the phase did, by thread; what entered `research/` (with
identifiers); what the ledger decided. This is where history goes; it is
removed from `STATE.md` at the same time.

## Cycle retrospective (after the last round of a cycle)

Done by the dispatcher session, not a round session, when `STATE.md` says
`next_round_kind: retrospective`. It writes
`workshop/cycles/CCC/retrospective.md` and a copy in
`workshop/retrospectives/` (numbered after the last one), looking at the
cycle as a research process:

* the cycle plan's progress outcomes: met, not met, why;
* each phase: did its focus (if it had one) do what it was for;
* the numbers (rounds, reviews, entries, statuses changed, cost);
* **the format itself**: number of phases, their order and focus, whether to
  add another focus (examples: a *consolidation* phase that only writes
  F-entries; a *proof* phase; a *replication* phase where results are
  rebuilt independently; a *problem-session* phase on one question), the
  phase length, the conference cadence.

It then makes the changes it decides on (this file, `ROUND.md`, `config.yaml`,
templates, `README.md`), says what it changed in the retrospective, sets
`next_round_kind: planning` for the next cycle, and pushes.
