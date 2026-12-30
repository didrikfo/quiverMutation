# Retractions

Things believed and then found false, newest first. These are kept because a
recorded wrong belief stops the same reasoning being repeated; a tidied-away one
does not. See [`README.md`](README.md).

---

## R-021 — "Step (R) of E-415: the cone of the Theorem T natural map returns at every p2, so existence of the returning cone is explained at the four pair-case LNAs", at four-LNA scope: false as stated
*retracted 2026-12-30* · corrected by E-418 (workshop round 166, theorist, refereed by skeptic; ledger round 168)

Held: E-415 gave (R) as the missing step explaining the Theorem C certificate (Theorem T, Lemma D, Theorem C').

**False.** Counterexamples 3033030 and 56055044030 (E-418); the repair (R') also fails at 250404400, n = 11. Not retracted: Theorem T's hypothesis on two nu codes (E-418), Lemma D' and Proposition S (conditional on (G), (W)), and the bounded orbit at full periods (Theorem N, E-419). Open: half periods for indecomposable X, step (H).

---

## R-020 — "(8,5)(10,4)+(14,2) does not lower its overlap at k = 4" (E-336's null for the (14,2) bystander, read as a control for E-330), at depth-limited scope: a depth artefact
*retracted 2026-12-26* · corrected by E-412 (workshop round 163, maverick, refereed by theorist; conference round 164)

Held: E-336 reported that the bystander (14,2) does not lower the maximum overlap 3 -> 2 at k = 4, margin 1, so only (13,2) and (12,3) were controls.

**False as a statement about the cell.** It lowers at k = 5: the k = 4 null was a depth artefact (E-412). Not retracted: that a control exists for E-330's null at this shape; the (13,2), (12,3) controls stand. H-010 stays SUPPORTED; its bystander cells remain open.

---

## R-019 — "Each nu-shift family of an LNA is exactly one periodic nu-orbit" (E-355's pattern, carried in STATE's weakest claims), at uniserial scope: false at N_14(5) and N_15(8)
*retracted 2026-12-03* · corrected by E-362 (workshop round 142, maverick, refereed by experimentalist; conference round 144)

Held: E-355 (six certificate algebras, n = 10-15) and the STATE.md weakest-claims line "two families = two orbits" read each shift family as one periodic nu-orbit among uniserials.

**False.** N_14(5) = <2,6,6] has 4 periodic uniserial nu-orbits (10 + 5 + 2 in the (12, 2) family, 1 in (5, 1)); N_15(8) has 3, although N_15(8) ~ N_15(3) (LMR Prop 4.1(3)), which has one orbit per family. The orbit count seen by uniserials is not a derived invariant. The orbits are distinct by a K0 Coxeter-class check independent of the nu code (rebuilt by the referee).

**Scope of the retraction.** Uniserial modules only; non-uniserial periodic objects never examined (whether they join the orbits or add a family is open, H-033). The two shift families themselves (F-058) stand. Not retracted: F-058's non-FCY certificate.

---

## R-018 — "The gate (`isMutable` / `isTiltingAtVertex`) decides tilting at a vertex" (E-310 (15)'s cyclic-parent clause), at library scope: false on cyclic monomial parents
*retracted 2026-11-19* · corrected by E-340, E-329 (workshop rounds 131, 126; conference round 132)

Held: E-310 (15) read the library gate as exact (admitted exactly when the vertex mutation is tilting) for random parents including cyclic ones.

**False for cyclic parents.** On cyclic monomial walk parents from random acyclic roots (n = 5-8, depth 2-3, 600 roots, 18 145 (side, vertex) rows) the library gate over-admits 39 times (34 at n = 5, 4 at n = 6, 1 at n = 7), each Hom-verified non-tilting against the exact gate; the planted E-329 bag gives gate != Hom as well. Mechanism: a non-simple nonzero path into v with d_w >= 2 when a cycle lies upstream of v (E-338 (c)). Only 1 of the 39 rows is a step with a result E-310 (15) claimed.

**Scope of the retraction.** Library functions on cyclic monomial parents, n = 5-7 (rows not deduplicated; non-monomial cyclic nodes skipped, 1 320 of 3 344). Not a statement about any LNA walk: none checked (n = 6 depth <= 5, n = 7 depth <= 4, n = 8 depth <= 2) reaches a cyclic node, and `mutationSearchDepthFirst` never expands one (search.py:446). The acyclic gate is exact on 298 337 of 298 337 random cases (E-327). Still owed: `isMutable` / `isTiltingAtVertex` refusing when a cycle reaches i.

---

## R-017 — "A Coxeter key group is one derived class, and the key guard keeps a walk inside it"
*retracted 2026-11-11* · corrected by E-314, E-317, E-318 (workshop rounds 119, 121, 122; conference round 124)

Held (never as one sentence, but in the guard's design, `mutationSearchDepthFirst`'s old docstring and H-015's sufficiency reading, E-034, E-096, E-155): walking under the gate and the Coxeter-key guard stays in one derived class, so equal key means one class.

**False.** The key (Coxeter polynomial) is a coarse invariant: key groups hold several derived classes, split by SNF(S) of S = C + C^T (a derived invariant, necessity step E-308): the n = 9 F-010 group 18 + 18 (F-010; erratum, E-407: SNF(S) is constant on that group, it is split by q_S), the n = 11 group of 72 as 13 + 59 and the n = 12 group of 47 as 14 + 33 (E-314, E-317). And the guard does not keep a walk in its class: at n = 11 a gate-admitted key-kept J != 0 right mutation changes SNF(S)'s tail from (2,4) to (2,2), and a 5-step key-guarded F/R walk joins the inequivalent LNAs 003033030 and 030330030 (E-318, rebuilt by the skeptic with three SNF routes; one hit in 20 roots searched). What survives: under the J = 0 premise (H-023) every step the library's F-only walks take preserves the class, and no recorded LNA-to-LNA merge at n <= 10 uses a J != 0 step (E-321). **Open points:** the n = 11 and n = 12 splits and the crossing rest on SNF(S) alone (a second invariant independent of S is not yet computed; the Coxeter polynomial is equal by construction); the crossing is one instance. **Lesson:** a guard that is necessary for equivalence says nothing about sufficiency until a crossing is looked for with a power control.

---

## R-016 — "The repo's gate and F/R convention fail on non-minimal relation presentations with a redundant length-3 relation" (E-310, H-030's wording; seed 1614 '0 of 8 after deletion')
*retracted 2026-11-06* · corrected by E-312 (workshop round 119)

E-310 and H-030 reported 74 anomaly lines in 9 of 206 non-minimal parents and that seed 1614 (n = 5) failed 8 of 8 vertex/side cases and 0 of 8 once the redundant relation was deleted, read as a presentation dependence of `isMutable`/`mutateAtVertex`/`reduce`.

**False as a claim about the repo.** The round-118 harness (`workshop/rounds/118/skeptic_conv3.py`, `repo_input`) encoded the coefficient -1 as 32002 = 32003 - 1; the repo computes over the rationals, where that is a different algebra (E-312). With -1 passed as -1, seed 1614 fails 0 of 8, and the E-310 sample's failures fall from 71 to 8, all E-080-type over-admissions on minimal presentations. The "0 of 8 after deletion" power control changed the coefficient, not the minimality. What survives of E-310: the parallel-arrow/cyclic results, the H-020 delta part (E-310 (14)), and the E-080 over-admission on minimal length-3 presentations. Lesson: a harness that feeds the library an encoding must be checked against the library's number type before a library failure is claimed.

---

---

## R-015 — "The (4,7)/(7,4) lone-3 class at n = 15 is messy: 12 image keys at K >= 5" (E-263), and "the K-threshold is (n-1)/2 - 2 for every lone-3 row" (H-026's wording)
*retracted 2026-11-04* · corrected by E-301 (workshop round 114)

E-263 reported 12 image keys at K >= 5 for the 21 045-row (4,7)/(7,4) class, and E-296/H-026 carried it as "non-lone (4,7)-type classes: messy" and as a falsifier ("a lone-3 row at n = 11..15 whose threshold differs") that was thought not to have fired.

**False.** The round-097 scan wrote each row as `"".join(map(str, r))`, so an entry >= 10 took two characters and the digit-by-digit parse of `ends` produced wrong rows: 440 of the 21 045 h = 4 lines are malformed (the h = 5 files have none). A clean count gives K = 3, 4: 2 image keys; K >= 5: 1 key, so K0 = 4. That class is a lone-3 class with a smaller threshold than the central one, and the same holds off-centre at n = 13 and 17 (K0 = min(h, n-4-h) on 7 of 7 classes with a split, a fit). So H-026's formula (n-1)/2 - 2 is the central class only. **Lesson:** a separator-free text format breaks silently when a field reaches two digits; check the line length of every stored hit file.

---

## R-014 — "A_n and B_n are derived equivalent only at n = 9, 10" (E-218 title)
*retracted 2026-11-01* · corrected by Fosse arXiv:2305.06642 Cor. 4.6, Thm 4.2/4.5 (LaTeX read, E-280, E-285) -> E-285

E-218's title said "equivalent only at n = 9, 10", for A_n = kA_n/rad^(n-1) against B_n (one 3-arrow end relation), n = 6..12. Its Scope sentence said "known only at n = 9 ... and n = 10", a statement about what the workshop knew; the title reads as a claim of inequivalence elsewhere.

**False as a claim.** A_n ~ B_n for every n >= 5 (Fosse Cor. 4.6; quipu isomorphism computed n = 4..12, E-285), though A_n is not joined to B_n by the orbit + mirror moves (E-218, E-247, E-280). What survives of E-218 is "same Coxeter key, not joined by moves" and the orbit counts. E-247 only inherits E-218's scope and has no such sentence.

## R-013 — "A quiver with parallel arrows is a limitation of the model, and harmless"
*retracted 2026-09-18* · corrected by `arrowPaths` and the arrow-indexed procedure → F-039

NOTES.md said it as a known gap, and F-038 said it as a reading of its own
measurements:

> **Parallel arrows are rejected outright**, because a path is a vertex sequence
> and so cannot name which of two parallel arrows it uses.

> *Parallel arrows* are a limitation of the model, not of the procedure [...]
> These are harmless to answers. `procedure.isMutable` refuses mutation at *any*
> vertex of a quiver that has parallel arrows anywhere, so such a node is
> terminal; and a quiver on `n` vertices with `n - 1` arrows two of which are
> parallel cannot have a path of length `n - 1`, so it can never be mistaken for
> a line either.

**Every sentence of that is true, and the conclusion does not follow.** "Harmless
to answers" was argued from the node being terminal — but the node is terminal
*because of the limitation*, and what lies beyond it is a region of the mutation
graph the search could not enter. At `n = 7` and depth 5 there are 75 such nodes;
each is a correct mutation of a correct algebra, and each was a dead end. The cost
was not a wrong answer, it was the answers never looked for.

Two further things were wrong and neither was noticed, because a node nobody
descended from is a node nobody checks:

* **The Coxeter key of such a node was wrong**, since two parallel arrows are two
  paths and the Cartan matrix counted one. So the whole parallel column of
  F-038's table measures the invariant's mistake, not the procedure's — and once
  the guard was in, the guard *refused those steps*, turning a dead end into a
  pruned branch for a reason that did not exist.
* **The procedure itself was reading three of its own steps wrongly**, in ways
  only a parallel pair makes visible: step 5 divided a relation by the *target*
  of an arrow rather than by the arrow, step 7 skipped a target outright whenever
  two relations `i ~~> k` gave it two arrows `i* -> k`, and a relation carried
  past the mutated vertex could not tell the new composite arrow from an arrow
  that had those endpoints already.

**The lesson, and it is the third time this repo has written it down.** A
limitation recorded as "harmless because we refuse to go there" is not a
measurement of harm; it is a measurement of where nobody has looked. R-005 and
R-012 both end with a version of *landing on the right object is not evidence of
having got there legitimately*; this is the mirror of that. **Never going
somewhere is not evidence that there is nothing there.** The way to retire a gap
of this shape is to lift it and re-measure, which cost a day and found two bugs
in the procedure and one in the invariant.

**What it invalidates.** No published classification: the parallel column of
F-038's table, and the reading of `paths.numberOfPathsUpToRels` as a sound cheap
count, and any statement of the form "the search reached nothing from here".
Every answer at `n <= 8` is recorded at a line, a line has no arrow to spare for
a parallel pair, and the sweeps of F-039 lose and gain no line at `n = 6` or
`n = 7`.

---

## R-012 — "Every step of the procedure is a tilting mutation, so a path the search finds proves derived equivalence"
*retracted 2026-09-18* · corrected by the `coxeterGuard` in `search.mutationSearchDepthFirst` → F-038

`search.linesReachedFrom` said it in as many words:

> the polynomial says two algebras *could* be derived equivalent, and a mutation
> path from one to the other says they are, since every step of the procedure is
> a tilting mutation.

Every step of the *procedure* is. Every step the *search took* was not. The
search gated on `mutationIsPossibleAtVertex` alone, and that criterion rules
mutation out rather than in — a step it admits can still fail to be a derived
equivalence. At `n = 7` and depth 6 there are 97 quivers in the search tree,
acyclic and with no parallel arrows, whose Coxeter polynomial has moved, and the
search descends from every one of them (F-038).

**This is R-005 again, in the other half of the codebase.** R-005 found 38
rewrites accepted on admissibility alone whose orbits had the wrong Coxeter
polynomial 6561 times out of 8388, and its conclusion was that verification needs
three things: the predicted result, every step admissible, and the polynomial
unchanged. That conclusion was applied to `lnaMoves.verifyMove` and to
`movesFrom`, and **not** to the search, which is the thing that produces most of
the repo's positive claims. The lesson did not travel.

**What it does and does not invalidate.** Not as much as it might: across
96,349 lines collected at `n ≤ 8`, every one carried the starting Coxeter key, so
no answer at those sizes was wrong. All four merges the overnight run reported
(E-032) were re-derived and replayed one mutation at a time, and all four are
clean. What is now untrustworthy is any *unverified* positive claim from a deep
search — and the fix is to re-run it with the guard, not to assume the worst.

**The general lesson, which R-005 already wrote and this repeats:** landing on
the right object is not evidence of having got there legitimately — and a
correction recorded in one module is not a correction until every module that
makes the same assumption has been checked.

---

## R-011 — "The two ends of the quiver are not the same end" (F-025)
*retracted 2026-09-16*

F-025 claimed an asymmetry between the source and the sink of the line: a pair
of relations of unequal length comes apart against the sink and not against the
source. The evidence was that `(0:l) (1:m)` with l < m loses an arrow at the
sink under two right mutations, and that *the same rule written at the left end*
gives 1 confirmation and 3 failures.

**The mirror was the wrong mirror.** Mirroring a rule is not reflecting its
pattern and keeping the mutations; it is the **relation dual** -- reverse every
arrow *and* exchange right mutation for left. Under that transform

```
    right end:  (0:l) (1:m)  ->  (0:l-1) (1:m)         via [2, 2]
    left  end:  (0:m) (m+1-l:l)  ->  (0:m) (m+2-l:l-1) via [-(m+1), -(m+1)]
```

and the left-hand one holds: 4 confirmations, no failures, at every `(l, m)`
tried. What was compared against it instead was the *same pattern* at the other
end, and that is a different configuration -- a pair sharing a start rather than
a pair sharing an end -- so of course it behaves differently. The ends are
mirror images; the pattern was not.

**What survives.** The rule itself, and the family: `(0:l) (1:m)` shortens at the
sink for every 3 <= l < m <= 9, 21 members, 4 confirmations apiece, and its dual
does the same at the source. The probe results behind it are also untouched --
`(1:3) (2:6)` planted at the source really does reach only two LNAs. What is
withdrawn is the *interpretation*: that asymmetry belongs to the pattern, not to
the quiver's ends, and no reading of the procedure is needed to explain it.

**What it cost and what it bought.** The mistake was worth making, because
looking for its cause turned up the transform itself, which the table had never
been closed under: 410 rules were missing their duals, all 410 verify, and they
are generated now (F-026). A wrong mirror is how the right one got written down.
E-026.

---

## R-010 — "Wider rules are what unlock the heavily overlapping LNAs" (H-003)
*retracted 2026-09-16*

H-003's measurement half is right and is now F-021: the rows a classification
search still has to place are exactly the heavily overlapping ones, all 786 of
them at n = 9. Its **diagnosis** -- that the rules found so far are too narrow,
and that wider ones would reach them -- is wrong for the configuration that
dominates the leftovers.

**What was believed.** That discovery kept finding rules which keep an LNA inside
the almost separate set because the windows searched were too small, and that
aiming discovery at bigger patterns would produce rules crossing the line.

**What is true.** An *isolated pair* of relations sharing two or more arrows --
434 of the 786 rows left at n = 9 have no heavily overlapping run longer than
that -- cannot have its overlap reduced by any interior sequence, at any window
width tried. Planted in the middle of A_13, it reaches 8 LNAs at three mutations,
14 at four, 22 at five and 34 at four with the mutations allowed twice as far
out, and **every one of them still has the pair** (F-022, E-021). Widening the
window is not a dial that turns here; it reaches further along the quiver and
finds the same thing.

**Where the diagnosis does hold, and why that misled.** A heavily overlapping run
of *three* relations does dissolve under an interior rule, and the rules that do
it are wide -- the window-5 and window-6 entries found at length 8 and in E-011.
So the belief was confirmed every time it was tested on a triple, and the pair,
which is the commonest core by a factor of four, was never the thing being
tested.

**What corrects it.** The overlap of an isolated pair is reduced at an **end** of
the quiver, not by a wider window: two mutations at the source or sink delete one
of the two relations (F-022). That is a rule the framework could not even state
until it grew anchored descriptions, because it is false at every other position
-- so no amount of searching for *floating* rules, at any width, was ever going
to find it. E-021, E-023.

---

## R-009 — "A rewrite that verifyMove confirms with no failures is a rule"
*retracted 2026-09-15*

`verifyMove` enumerates every admissible LNA of each length it is given, matches
the rule at every window position and checks all three conditions, so
`confirmed > 0 and failures == []` reads like verification. It is not, unless the
lengths are chosen to fit the rule. The lengths have to follow the **window**.

**What it cost.** The three-mutation interior run (E-011) verified everything at
the fixed lengths 7 to 10, the range E-010 had used. A window of 9 arrows fits in
A_10 at exactly one position -- flush against both ends -- so each of its 30 rules
got **one** confirmation from **one** length and was reported as verified.
Re-checked at length 11, where the window can sit clear of the ends, **all 30
failed**: not thin evidence, wrong rules. Example: window 9,
`(1:2) (4:2) -> (0:2) (5:2) (7:2)` via `[2, -7, 9]`, applied to `020020000` at
length 11, does not even land on a line quiver.

This is H-007 again, on the other side. Discovery was moved into the interior of
A_13 and A_14 precisely so that an end effect could not pass for a rule -- and
then the verification put the window back flush against the ends, where every
special case applies at once, and let the end effects through.

**The correction.** Verify at `width + 1 .. width + 4`, so the window has room to
move; require confirmations at **two or more lengths**; and drop a rule that
cannot get them within the affordable range rather than keeping it on one.
`discover.py` derives the lengths from each rule's width (`--verify-span`,
`--verify-cap`), and `tests/test_lna_moves.py::lengthsToCheck` already did this
for the table -- which is why nothing false ever reached `VERIFIED_MOVES`.

**The general lesson.** A count of confirmations is not evidence until you know
how many *positions* produced it. One position is one case, and one case at the
only place a window fits is the worst case there is.

---

## R-008 — "LNAs are gentle, so the Avella-Alaminos-Geiss invariant applies directly"
*retracted 2026-09-15*

Written into `research/literature/README.md`'s candidate list and into NOTES ideas
14 and 22, as the plan for an independent separation of the cospectral pair.

**Wrong twice.** A gentle algebra's ideal is generated by paths of **length two**;
an LNA with a relation of three or more arrows is a string algebra but not a
gentle one. And an LNA that *is* gentle is derived equivalent to the path algebra
of A_n, by operation 2 of `cor:EquivNakayamaAlgebras` applied to every one of its
relations — so the gentle LNAs are a single class and a gentle invariant has
nothing to separate. Neither member of the cospectral pair has a gentle member
among its 18.

**The correction.** F-019. The candidate list and both ideas now say so. What
survives of idea 22 is the fallback it already named: Hochschild cohomology, which
is a derived invariant of any finite-dimensional algebra.

**How it slipped in.** The LNAs are special biserial and monomial on a quiver of
maximum degree 2, which is most of the definition of gentle, and the one
remaining condition is the one that fails. Worth the general lesson: a definition
that is "obviously satisfied except for one clause" is where to look, not where to
stop.

---

## R-007 — "Step 7 of the mutation procedure is about the new arrows themselves"
*2026-09-14* · corrected against the paper's own words, → **F-015**

The summary in `literature/` had step 7 as

> `Σ_r ε_r r̄ = 0` is a relation iff `Σ_r ε_r (r/α) = 0` is one in `Q`, for every
> `α` out of `i`

which reads as a statement about the arrows `r̄`, with scalar coefficients. It is
not. The paper says the `ε_r` are **linear combinations of paths `t(r) → l`**, for
**any** vertex `l`, and says it as an **if and only if**. So step 7 is about every
path out of `i*` — an `r̄` followed by a tail — and it determines them completely:
the relations out of `i*` to `l` are exactly the kernel of the map that
precomposes with each `α*`.

**What the abridged reading cost.** Half a day, and nearly the wrong decision.
Writing the procedure on coefficients, I implemented step 7 as that kernel, found
it disagreed with the trusted implementation in 2 of 37470 walk steps, and could
not tell which was right: both preserved the Coxeter polynomial, both survived a
there-and-back mutation, and both reached the quipu the theorem names. I was
about to revert the switch and file the disagreement as an open question. The
paper's actual sentence settles it in one reading: the kernel is right, and the
old implementation was **missing relations**.

**The lesson, and it is the point of `literature/` existing.** A summary that
abridges a statement can be worse than no summary, because it reads as
authoritative. The rule going in: **quote the statements the code implements,
verbatim.** Step 7 is now quoted in full, and the two things the abridgement
dropped — that the coefficients are paths, and that it is an iff — are called out
under the quote, because both are what made it misleading.

**Also corrected:** the same summary said the admissibility criterion was a
condition for mutation being *allowed*. The paper gives it as two cases where
mutation is *impossible*, and says explicitly that the homological condition is
in general **not** equivalent to a condition on the quiver. Ruling out is not the
same as ruling in, which is why the stricter of our two implementations stays the
search's gate.

---

## R-006 — "The workbook's n = 9 classification has 19 classes"
*2026-09-13* · superseded by **F-011**

**Challenged 2026-09-14, upheld, challenge withdrawn 2026-09-15 → F-014.**
The objection was that the two quipus are isomorphic after all, being related by
the exchange of an end segment of the main string with the cord at the outermost
foot. That exchange is real and was already implemented; it does not relate
these two, whose trees have diameters 6 and 5, and the analogous pair is two
separate rows of the paper's own n <= 8 table. The objection was withdrawn by
its author the next day as a misread — the quivers had been manipulated in the
head rather than on paper.

Kept, with the outcome, for two reasons. The exchange **is** a real symmetry of
the notation and mistaking its reach is an easy error to repeat — F-014 now pins
where it does and does not apply, including that it fails at an interior gap.
And it is the record of a doubt that was answered rather than left hanging, which
is the more useful half of "nothing is deleted".

The hand-made classification merged two classes of 18 into one of 36. Every other
class matches the computed partition exactly, and the computed partition refines
the workbook's 65 unmerged classes with no contradiction anywhere — so this is one
merge too many, not a disagreement about the rest.

The over-merged pair is the cospectral one of F-010:
`P^(1,4)_(1,0,1)` (containing `3060000` = A_{9,(1,3)}^{(3,6)}) and
`P^(1,2)_(1,1,2)` (containing `3004000` = A_{9,(1,4)}^{(3,4)}). Each contains an
LNA with almost separate relations naming its quipu, the two quipus are
non-isomorphic trees, so the classes are distinct.

**Why it happened:** merging on equal Coxeter polynomials. That is right for every
length up to 8 and first goes wrong at 9 — exactly where F-010 says it must.

---

## R-005 — "A discovered rewrite that produces the predicted LNA is a valid move"
*2026-09-13* · corrected in `lnaMoves.verifyMove`

The first version of move verification checked only that applying a rewrite's
mutation sequence produced the predicted relation lengths. **38 rules passed on
that basis, and the orbits they generated had the wrong Coxeter polynomial 6561
times out of 8388.**

A mutation applied outside the procedure's admissibility condition still returns
a quiver — just not a derived equivalent one. So a rewrite can land on exactly the
predicted LNA and be entirely false.

Verification now requires three things, and all three are needed: the predicted
result, **every step admissible**, and the Coxeter polynomial unchanged. Under
that, 16 of 67 candidates survived. `movesFrom` also only walks admissible
mutations now.

**The general lesson:** in this setting, landing on the right object is not
evidence of having got there legitimately.

---

## R-004 — "Right mutations slide a maximally overlapping pair to the right"
*2026-09-13* · corrected by **F-013**

As originally described, and as I first implemented it. Empirically they slide it
**left**; the rightward slide is two *left* mutations, and at the **target of the
second relation** (`v + l + 1`), not at `v + l` as I first guessed.

Cheap to get wrong and cheap to check, which is the argument for verifying a rule
against the engine rather than reasoning it out.

---

## R-003 — "A two-path relation can be read as a sum"
*2026-09-13* · corrected by **F-006**

`relationAlgebra.fromPathSet` read every relation in the set-of-paths model as a
sum with all coefficients +1. For a two-path relation that is wrong: two paths
written as a relation means commutativity throughout this codebase, so `p - q`.

Cost: nine apparent failures in the reduction check of F-008, every one of them
this reading rather than a fault in the code being checked. Nearly led to
"reducePathAlgebra is broken", which it is not.

---

## R-002 — "An intermediate quiver already seen need not be explored again"
*2026-09-13* · corrected in `lnaMoves.localMutationSequences`

Pruning on mere membership of a `seen` set. A state first reached deep in one
branch then blocked a later branch that reached it with more steps remaining, so
the search **found fewer LNAs at `maxSteps=3` than at `maxSteps=2`** — which is
how it was noticed. The set now records how many steps were still available.

Worth remembering for any future bounded-depth search here: monotonicity in the
depth bound is a cheap self-check, and it caught this immediately.

---

## R-001 — "Verification can enumerate all tuples of relation lengths and filter"
*2026-09-13* · corrected in `lnaMoves.verifyMove`

That is 10^8 tuples at length 10, against the 4862 LNAs that actually exist there.
Enumerate the admissible LNAs directly. Verification at length 10 went from
impractical to about a second, which is what made re-verifying the length-8 rules
at greater length possible at all.
