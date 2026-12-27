# Glossary

The words this project uses, what each one means *here*, and where it is
defined or measured. Many are ordinary mathematical terms used in a narrower
sense; several are this project's own coinages, and a few mean something
different in the code from what they mean in the literature. When a term is
backed by a finding or a function, the pointer is given so the definition can
be checked rather than trusted.

Identifiers like `F-028` are entries in [`research/`](research/): `F` findings,
`H` hypotheses, `R` retractions, `E` experiments. Module names are under
[`quivermutation/`](quivermutation/).

**[Equivalences that save work](#equivalences-that-save-work)** at the end lists
every symmetry the project knows about, which parts of the code already use
each one, and which do not yet. Read it before you design a run.

---

## Contents

1. [Notation](#notation)
2. [Quivers, relations and algebras](#quivers-relations-and-algebras)
3. [Mutation](#mutation)
4. [Equivalence, classes and invariants](#equivalence-classes-and-invariants)
5. [Shapes of relations on a line](#shapes-of-relations-on-a-line)
6. [Moves](#moves)
7. [Walks and verdicts](#walks-and-verdicts)
8. [The core census](#the-core-census)
9. [Sampling long lengths](#sampling-long-lengths)
10. [Searching and deduplication](#searching-and-deduplication)
11. [Runs, ledgers and records](#runs-ledgers-and-records)
12. [Shapes](#shapes)
13. [Equivalences that save work](#equivalences-that-save-work)

---

## Notation

**`n`, length.** The number of vertices of the line `1 -> 2 -> ... -> n`. "Length
12" and "`A_12`" mean the same line. It is *not* the number of arrows, which is
`n - 1`.

**Relation-length row**, `relLengths`, *row*. The standard way to name an LNA:
entry `i` (1-based) is the number of arrows in the relation starting at vertex
`i`, and `0` means no relation starts there. The row has `n - 2` entries,
because a relation needs at least two arrows. `0450000` at `n = 9` has a
four-arrow relation `2 -> ... -> 6` and a five-arrow relation `3 -> ... -> 8`.
Written as a tuple in code (`(0, 4, 5, 0, 0, 0, 0)`) and as a string in names.

**Class name**, e.g. `A7_22300`. An LNA's row prefixed with its length. Classes
in a classification table are named after the LNA that seeded them.

**Relation string**, e.g. `1;2;3|3;4;5;6`. Each relation as its vertices joined by
`;`, relations separated by `|`. The key of a classification table's rows.

**Mutation sequence**, e.g. `[4, 1]`, `[-5, -5]`. The vertices to mutate at, in
order. A positive entry is a **right** mutation, a negative one a **left**
mutation. See [Mutation](#mutation).

**Quipu notation**, `P^(m)_(k)`. The quipu with main string pieces `k_0 .. k_r+1`
and cord lengths `m_1 .. m_r`, as in arXiv:2305.06642. Not unique: one quipu can
be read along its main string in several ways, and
`quipuForms.quipuParameters` picks the lexicographically smallest reading.

**`C(p_1, ..., p_t)`**. The canonical algebra of weight type `(p_1, ..., p_t)`,
e.g. `C(2,4,4)`. In the hereditary-form column it means "has the Coxeter
polynomial of that canonical algebra", which is **not** a proof of anything -- see
*hereditary form*.

**Word**, *core word*. A row with its leading and trailing zeros removed, used
to name a configuration independently of where it sits: `45`, `504`, `3344`.
See [The core census](#the-core-census).

**Offset**. Where a word is placed in a row: the number of zeros in front of it.
`45` at offset 1 in a line of 11 is the row `045000000`.

**Slide**. A word's verdicts at every offset, read from the source to the sink,
as letters: `i` inside, `o` outside, `?` undecided, `.` not run. `45` at
`n = 13` is `iooooii`.

---

## Quivers, relations and algebras

**Quiver.** A directed graph, possibly with several arrows between the same two
vertices. Held as a `networkx.MultiDiGraph`.

**Path.** A sequence of composable arrows. In `pathAlgebra` a path is written
as its vertex list `[1, 2, 3]`; in `arrowPaths` it is a tuple of
`(tail, head, key)` arrows, which is the only form that can tell two parallel
arrows apart.

**Relation.** An element of the ideal a path algebra is divided by. A **zero
relation** (monomial relation) says one path is zero, `[[1,2,3]]`; a
**commutativity relation** says two paths from the same source to the same
target are equal up to sign, `[[1,2,4],[1,3,4]]`. In the storage format `rels`
a relation is a *set* of paths with no coefficients, which cannot express
`2p - 3q` and cannot tell `p - q` from `p + q` (F-005, F-006); `arrowRels` holds
the faithful combination.

**Length of a relation.** The number of **arrows** in it, not vertices. A
"relation of two arrows" is `i -> i+1 -> i+2 = 0`.

**Path algebra with relations**, `PathAlgebra`. A quiver and an ideal of
relations. Every algebra in the project is one of these.

**Admissible.** Two uses. (1) An *admissible ideal* is one whose relations all
have length two or more and form a minimal generating set; on a line this is
exactly "the relations' starts strictly increase and their ends strictly
increase" (`lnaMoves.isAdmissible`). (2) A mutation is *admissible* at a vertex
when the procedure is allowed to run there -- see *gate*.

**LNA**, linearly oriented Nakayama algebra. The path algebra of the line
`1 -> 2 -> ... -> n` with an admissible ideal of zero relations. There are
Catalan(n-1) of them: 429 at `n = 8`, 58786 at `n = 12`, 208012 at `n = 13`.
`nakayama.LinearNakayamaAlgebra`.

**Kupisch series.** The lengths of the indecomposable projective modules, one per
vertex. Another encoding of an LNA, equivalent to the row.

**Source, sink.** On the line, vertex `1` and vertex `n`. "The ends" means
these two. "The interior" means placements far from both.

**Quipu.** A tree of maximum degree three whose degree-three vertices all lie on
one path, the **main string**; the paths hanging off it are **cords**. A quipu
quiver orients the main string one way and each cord away from it.
`nakayama.QuipuAlgebra`. The trees of type `A`, `D` and `E` are quipus.

**Quipu with relations.** A quipu quiver that carries a nonzero ideal. The
candidate family for the classes the quipu theorem misses (F-034, H-014).

**Hereditary algebra.** A path algebra with no relations. For a tree, all
orientations are derived equivalent and the underlying tree is a complete
invariant.

**Parallel arrows**, *bundle*. Two or more arrows with the same tail and head.
The mutation procedure produces them (step 1 and step 3), so the model has to
state them; a *bundle* is the set of arrows between one pair of vertices. NOTES
"Parallel arrows", F-039, R-013.

**Kronecker quiver.** Two vertices, two parallel arrows. The smallest quiver
whose Coxeter polynomial the vertex model got wrong (F-039).

**Relation dual**, *opposite algebra*, *mirror*. Reverse every arrow. On a line
this sends vertex `v` to `n + 1 - v`, a relation `s -> s + l` to
`n + 1 - s - l -> n + 1 - s`, and exchanges right mutation for left. Takes the
`45` core at offset `o` to the `504` core at offset `n - 7 - o` (F-042).
`nakayama.LinearNakayamaAlgebra.relationDual`, `lnaMoves.dualRule`. It keeps an
LNA's derived class (F-026, F-032), and the move table is closed under it, so
it is a working symmetry of every walk as well (F-026, R-011).

---

## Mutation

**Tilting mutation.** Replacing one indecomposable summand of a tilting complex
to get another, which gives a derived equivalent algebra. The project computes
it combinatorially.

**The procedure**, *steps 1-7*. The combinatorial rule of arXiv:2112.08129 that
turns a quiver with relations into its mutation at a vertex. `procedure`.
Step 1 adds composite arrows, step 3 adds an arrow per relation out of the
vertex, steps 4 and 5 produce sums and differences, step 7 is a kernel
computation (R-007). The result is not reduced; see *reduction*.

**Right mutation, left mutation.** The two directions of mutation at a vertex.
Left mutation at `i` is computed as dual, right mutation, dual
(`leftQuiverMutationAtVertex`). The two are not inverse at the *same* vertex
label, because the procedure relabels.

**Reduction**, *cleanup*. `reducePathAlgebra`: substitute out every relation that
contains a single arrow, then drop relations lying in the ideal of the others.
F-008.

**Gate**, *admissibility gate*. `mutationIsPossibleAtVertex`: whether the
procedure may be run at a vertex. It rules mutation **out**, not in: the
theorem's condition is on the algebra, not the quiver, so passing the gate does
not prove the result is derived equivalent (F-016, F-038, R-012).

**Coxeter guard.** A search refusing any step whose Coxeter key differs from the
start's, since such a step cannot have been a derived equivalence (F-038).

**Double mutation.** `proposition:doubleMutation` of arXiv:2310.08346: two left
mutations at the end `t` of a relation `r: s -> t` shift the relations crossing
`r` by one. The mechanism most of the rule table was approximating (F-032).
`doubleMutation`.

**BGP reflection.** Reversing all arrows at a source or sink of a relation-free
quiver. Right mutation at a source of a relation-free tree is exactly this, so
all orientations of a tree are one **mutation** class (F-036). `reflections`.

**Sign gauge.** Rescaling an arrow by a nonzero scalar is an automorphism of the
path algebra, so `p = 0` and `-p = 0` present the same algebra. The procedure's
output depends on the choice, so a search must quotient by it (F-050).

---

## Equivalence, classes and invariants

**Derived equivalence.** Equivalence of bounded derived categories of modules.
What the classification is up to.

**Mutation equivalence**, *mutation class*. Connected by a sequence of
mutations. Implies derived equivalence; whether the converse holds for LNAs is
open (H-012). Anything proved with the free move is a derived statement only.

**Class.** An equivalence class of LNAs of one length. Which equivalence depends
on context: a classification table's classes are mutation classes as far as a
search found them, and merged by derived invariants.

**Quipu theorem**, `thm:QuipuToAn`. arXiv:2305.06642: an LNA whose relations are
*almost separate* is derived equivalent to the hereditary algebra of an explicit
quipu. F-003 inverts it, naming the class of such an LNA in constant time.

**Quipu class.** A derived class containing a hereditary quipu algebra;
equivalently, one containing an almost separate LNA.

**Piecewise hereditary.** Derived equivalent to a hereditary abelian category:
either a hereditary algebra or a canonical algebra. An LNA that is **not**
piecewise hereditary is in no quipu class, and `piecewiseHereditary` holds two
certificates of that (propositions A9 and A13 of arXiv:2310.08346). F-012 is
how a certificate propagates to longer LNAs.

**Canonical algebra**, *canonical type*, *weight type*. Ringel's canonical
algebras `C(p_1, ..., p_t)`. **Domestic** weight types are derived equivalent to
an extended Dynkin quiver (so to a quipu class); **tubular** and **wild** ones
are not. `C(2,4,4)` at `n = 9` is tubular.

**Coxeter polynomial.** The characteristic polynomial of the Coxeter matrix
`-C^T C^{-1}`. A derived invariant, not a complete one: it fails exactly at
cospectral quipus, first at order 9 (F-010). `invariants`.

**Coxeter key.** The Coxeter polynomial as an exact integer coefficient tuple,
hashable, computed by interpolation (`invariants.coxeterCoefficients`). What
tables are keyed by.

**Coxeter matrix up to Z-conjugacy.** A finer invariant than the polynomial;
separates the cospectral quipus the polynomial cannot (F-047).

**Cartan matrix.** Entry `(i, j)` counts the paths from `i` to `j` modulo the
relations. Two parallel arrows count twice (F-039).

**Euler form.** The bilinear form of the Cartan matrix. Indefinite plus periodic
Coxeter transformation certifies not piecewise hereditary (F-048).

**Cospectral quipus.** Non-isomorphic quipus with the same adjacency spectrum,
hence the same Coxeter polynomial, but not derived equivalent. One pair at
order 9, two at 10, four at 11, thirteen at 12.

**Hereditary form.** The relation-free quiver a search reaches from an LNA,
recorded as its underlying tree. A **complete** mutation invariant when it is a
tree (F-036). The classification column also carries two other values that are
*not* the same kind of thing: `not piecewise hereditary` (a certificate that
separates from every quipu class but may not merge) and `C(...)` (read off the
polynomial; may neither merge nor separate). NOTES "Naming a class", F-018.

**Brüstle's invariant.** A derived invariant of gentle and related algebras that
classifies the derived-tame LNAs outright (F-045). Not the
Avella-Alaminos-Geiss invariant, which does not apply directly (R-008).

---

## Shapes of relations on a line

**Overlap.** Two consecutive relations `(s, l)` and `(t, m)` share
`max(0, s + l - t)` arrows. `overlap.overlapProfile` lists it for each
consecutive pair; `maxOverlap` is the largest.

**Almost separate.** Every consecutive pair of relations shares **at most one**
arrow, i.e. `maxOverlap <= 1`. The hypothesis of the quipu theorem, so "what
the theorem names" and "almost separate" are the same set of LNAs (F-021).
`overlap.isAlmostSeparate`.

**Heavily overlapping**, *heavy overlap*. Two consecutive relations sharing two
or more arrows. Exactly what puts an LNA out of the quipu theorem's reach.

**Run**, *overlapping run*. A maximal sequence of relations linked by overlaps of
at least a threshold (`overlap.overlapRuns`).

**Heavy cluster.** A run at threshold two with at least two relations: a
connected block of heavy overlaps (F-040). "Single-cluster" and "two-cluster"
words are counted this way, from the row and not the word (`5600055` is one
cluster, because the six-arrow relation reaches across the gap).

**Free gap**, *free arrow between clusters*. Two heavy clusters with an arrow
that neither covers between them. Never seen outside a quipu class at `n <= 11`
(F-040).

**Barricade.** Two heavy clusters with a two-arrow relation walled in between
them. First fits at `n = 13` (F-040, E-037).

**Spectator.** A relation inside a rule's window that the rewrite leaves
unchanged. Most anchored rules need one (F-023). `spectatorMoves`.

**Frozen.** A heavily overlapping pair in the interior, which no bounded number
of mutations near it changes the overlap of (F-022).

**Reduced**, *stripped*. An LNA with no relation of two arrows. `stripLengthTwo`
deletes them all and gives the **reduced form**, the canonical representative
of the LNA's free-move class. `freeMoves.isReduced`, `freeMoves.reducedForms`.

---

## Moves

A **move** is a rewrite of a row into another row, known to preserve the class.
Every kind below comes with a statement of *which* class it preserves.

**Rule**, *move rule*, *the rule table*. A verified local rewrite of a window of
the row, carrying a mutation sequence: mutation equivalence. Found by discovery
and kept only if `verifyMove` confirms the predicted row, every mutation
admissible and the Coxeter polynomial fixed, at several lengths (R-005, R-009).
`lnaMoves.ALL_MOVES`.

**Window.** The stretch of arrows a rule reads and rewrites. `matchesAt` insists
no relation from outside reaches into it, which keeps rules honest and makes
some true families inexpressible (F-029, F-032).

**Floating rule.** A rule that holds at every position of the line.

**Anchored rule.** A rule that holds only against the source or the sink, where a
mutation can do what it cannot in the interior. Does most of the work (F-023,
F-024).

**Dual rule.** The relation dual of a rule. A rule's dual is always a rule
(F-026), so the table is closed under it.

**Edge moves.** The doubling and collapse at an end: a relation of `l` arrows at
the source with nothing starting at `2 .. l` gains a copy at vertex 2 under
`[-(l+1), -(l+1)]`, and dually at the sink. Inexpressible as a window rule
(F-029). `edgeMoves`.

**Pair slide**, *pair collapse*, *pair to triple*. Named families in the rule
table (F-013, F-022, F-030); most are single double mutations (F-032).

**Free move.** Adding or deleting a **relation of two arrows**, anywhere it fits.
`corollary:lengthtworelations` of arXiv:2310.08346: it never changes the derived
class. It has no mutation sequence, so it proves **derived** equivalence only
(F-028; whether it is also a mutation equivalence is H-012). It holds on a line
and on nothing else (F-035). A two-arrow relation never overlaps a neighbour by
more than one arrow, so the free move never changes whether an LNA is almost
separate: its whole value is **bridging** orbits, by removing or supplying the
spectator a rule needs.

**Plain walk**, `free = True`, `--walk plain` (the sampler's default). The free move as
every walk used it until 2026-09-22: delete every two-arrow relation, never add
one. One-way, so it can reach from `2404…` what it cannot reach from `0404…`
(F-052).

**Reduced walk**, `free = freeMoves.REDUCED`, `--walk reduced`. The walk on the
quotient by the free move: every state is a reduced row, and each step is a
move out of the reduced row or out of it with **one** two-arrow relation added,
stripped again (`freeMoves.reducedMovesFrom`). An LNA and its reduced form are
the same state, so they get the same verdict. Places strictly more than the
plain walk and costs 2x to 4x as much at `n = 11` and 12; its ledgers end in
`-reduced`. E-049, F-052.

**Shared walk**, `freeMoves.SharedWalk`, `--walk shared` (the census default).
Walks many rows of one length in one process and shares what each settles: a
union-find over classes (stripped row and mirror) carries "inside" to every row
of a class, and rows of closed orbits are never expanded twice. Plain first,
reduced only if that closes. Gives the reduced walk's verdicts at a thirtieth of
its cost at `n = 11` and 12, and wants **one worker per census**: split over
workers, each re-walks the shared orbits (E-050).

**Promotion.** A shared-walk unit recorded `outside` whose class a later unit
shows to be inside. The later unit lists it in `promotes`, and `--summary`
reads it as inside.

**Class-preserving operations** of `cor:EquivNakayamaAlgebras`: dropping short
relations, the exchanges at the first and last foot, and the relation dual
(`nakayama.LinearNakayamaAlgebra.classPreservingOrbit`). Checked against the
same symmetry on the tree side (F-014).

---

## Walks and verdicts

**Orbit**, *move orbit*. The set of rows the moves reach from a start.
`freeMoves.orbitOf` / `orbitReport`. **Forward only**: the moves are not
symmetric as rewrites, so an orbit need not contain the rows that reach it
(F-007). `derivedOrbits` is the symmetric version, a union-find over every row
of a length, affordable only up to about `n = 12`.

**Closed orbit.** The walk's frontier emptied: the returned set *is* the whole
forward orbit, and absence from it means something about the move set.

**Cap**, *orbit limit*. The row count at which a walk stops. A walk that stops
on it has measured the budget, not the moves (E-037).

**Join**, `movesJoin`. Walk out of two rows at once and stop where they meet.
Meeting proves equivalence; not meeting proves nothing.

**Meeting in the middle.** The same idea for mutation searches:
`search.meetingPoints` joins two algebras when their searches pass through the
same quiver, at twice the depth for the same cost (F-041).

**Certificate.** A row, path or proof that settles a question. An almost
separate row in an orbit certifies a quipu class; a failed criterion in
`piecewiseHereditary` certifies the opposite.

**Covered**, *placed*, *seeded*. An LNA is **seeded** when the quipu theorem
names it outright, and **covered** or **placed** when the moves carry it to a
seeded one. `freeMoves.coverage`.

**Inside, outside, undecided.** The three verdicts on one row (see
`batch.py` `CoresTask`):

| verdict | meaning |
|---|---|
| `inside` | the walk reached an almost separate row, or a join met one: a certificate of a quipu class |
| `outside` | the forward orbit **closed** without one: a statement about this move set, **not** about derived equivalence |
| `undecided` | the walk hit the cap and no join met: nothing was learned about the moves |

Never collapse `undecided` into `outside`. That is E-037.

**Leftover.** A row neither the theorem nor the moves place. In a sample it is
split into **closed** and **capped** leftovers, which are different facts.

**Outside band.** The run of offsets at which a core is outside, between its
head and tail (F-042, F-051).

**Reflection pair.** Two offsets of one core that share a closed orbit under the
reduced walk: `45@o` and `45@(n - 8 - o)`. Each pair's orbit also holds both
mirrors, so it is one self-dual class. An outside band is one orbit per pair,
not one orbit (F-053, E-052).

**Shared cap.** A shared-walk verdict of `undecided` given without walking,
because an earlier walk that ran out of budget already passed through the
start, so the two are one class (E-051).

**Reused.** A census verdict taken from another ledger of the same length for
the same row or its mirror, `"by": "reused"`. `inside` from any walk,
`outside` only from the same walk family (E-051).

---

## The core census

`python batch.py cores <n>`: put one small configuration into an otherwise empty
line at every offset, and give each placement a verdict.

**Core.** A short, heavily overlapping configuration of relations, named by its
word: `45`, `504`, `3344`. A catalogue word is not necessarily a core -- most
four-letter words are not LNAs at all (E-046).

**Catalogue.** Every word the digit ranges allow (`--max-word`, `--max-arrows`,
`--pair-word`, `--gaps`), sorted by length then value. Built the same way at
every length, so `--core-limit` cuts the same words everywhere. Under the
reduced walk it holds no word with a `2`, since that word is its reduced form at
another offset. Under either walk only the first of each **mirror pair** is
asked, unless `--no-mirror` (E-049).

**Placement.** A word at an offset in a line of length `n`: one unit of a
census, `45@1`.

**Alias.** A placement whose row holds a two-arrow relation. It is the same state
of the reduced walk as its stripped row, which is always another placement of
the same catalogue: `245@0` is `45@1`, `2045@k` and `2245@k` are `45@k+2`,
`2555@k` is `555@k+1`. Under the **plain** walk the two are not the same
computation and can get different verdicts, the alias being the better placed
(E-049), so the plain catalogue keeps them.

**Mirror pair.** A placement and its relation dual: `45@o` and `504@(n-7-o)`.
One verdict for both in every case measured (E-049). The census asks whichever
comes first in catalogue order, and `--summary` fills in the other.

**Single-cluster word, pair word.** A word with one heavy cluster, or two
single-cluster words joined by `--gaps` zeros. A gap counts **zeros**, not free
arrows: gaps 1 and 2 never separate the clusters (E-047).

**Head, tail.** How many offsets at the source end and at the sink end of a slide
are inside. H-020 says they belong to the core and not to the length.

**Interior verdict**, `P(c) v(c)^m S(c)`. H-020's amended form: a slide is a fixed
prefix word, the interior verdict repeated, and a fixed suffix word.

**Rescued.** A half of a pair word that is outside on its own but inside next to
its partner (E-047). Every rescue on record involves a `35` or a `36`, which the
reduced walk places alone at every offset: an artifact of the plain walk
(E-051).

**Overhang.** How many offsets of a core have no reflection partner in range
when the offsets are fitted to `o <-> s - o`; `0` is E-052's exact pairing. A
loose fit (large overhang on a short range) is weak evidence of a reflection
(E-055).

**Onset (of a core).** The length below which no two offsets of a core share a
Coxeter-key class, so nothing can pair; for `4056` pairs first appear at
`n = 14`. Read off keys, not explained (E-056).

**Ladkani criterion.** Prop. 2.3(c) of arXiv:1001.4765: an iff, computed as a
rank, for `T^+_k` to be a tilting complex, so for a mutation step to be a
derived equivalence. Agrees with the gate on every admitted step at `n <= 7`
and fails at the E-032 ALARM step (E-057).

---

## Sampling long lengths

`python batch.py sample <n>`: draw LNAs uniformly and put each through the cheap
pipeline.

**Uniform draw.** Exactly uniform over the Catalan(n-1) LNAs, by a dynamic
program over the enumerator's recursion (`sampling.sampleRelations`). Each draw
is seeded by `"<seed>/<index>"`, so a run can stop and resume, and a draw can be
re-run alone.

**The cheap pipeline**, `sampling.probe`. Theorem, then moves, then leftover.

**Leftover rate.** The fraction of draws left over. An **upper** bound on the true
rate, because the walk is forward only and capped. H-019.

**Depth.** With `--depth` above 0, a deduplicated mutation search out of each
leftover. Much the most expensive part.

---

## Searching and deduplication

**Mutation search**, `mutationSearchDepthFirst`. Enumerate mutation sequences to
a depth from one algebra, collecting the LNAs and relation-free quivers reached.
Finds a **lower bound** on each class.

**Depth.** The number of mutations in a sequence.

**Node.** One algebra visited by a search. Many nodes are the same algebra
(F-049).

**Canonical key**, `fingerprint.canonicalKey`. An exact name for an algebra
reached in a walk: vertex labels do not move under mutation, so the only
ambiguities are parallel-arrow naming and the sign gauge, and both are
quotiented out (F-049, F-050).

**Digest.** A hash of the canonical key, for holding a large visited set. A
collision costs recall, never soundness.

**Visited set**, `fingerprint.Visited`. What makes the search walk each algebra
once.

**Relation-free sighting.** A quiver a search reaches with no relations left,
recorded with its graph and path (`search.relationFreeSightings`).

**Merge.** Deciding two classes of a table are one. Allowed only on a proof: a
mutation path, a shared hereditary tree, or the free move; never on an equal
Coxeter polynomial alone (F-018).

---

## Runs, ledgers and records

**Task.** A resumable long job in `batch.py`: `sample`, `cores`, and the older
ones `python batch.py --list` names.

**Unit.** One piece of a task's work: one draw, one placement.

**Ledger.** The append-only JSON-lines file under `logs/` a task writes, one line
per finished unit. Everything that changes what a unit's **answer** means is in
the file name (orbit limit, join limit, depth, seed, walk), so two different
instruments never share a ledger. Filters (`--cores`, `--core-limit`, `--count`)
are not, so two nights can split one ledger.

**Budget**, `--budget-hours`. Stops a run cleanly; exits 2, which is what
`overnight.py` restarts on.

**Core-hours.** CPU time summed across workers. Divide by `--jobs` for wall
clock.

**`--plan`.** Prints the units a run would do and how many are left. Always
first at a new length.

**Night.** One `overnight.py` invocation, from the menu in `OVERNIGHT.md`.

**Finding, hypothesis, retraction, experiment** (`F-`, `H-`, `R-`, `E-`). See
[`research/README.md`](research/README.md). Nothing is deleted; a wrong entry is
marked and corrected in a new one.

**Status** of a hypothesis: `OPEN`, `SUPPORTED`, `CONFIRMED → F-nnn`,
`REFUTED → R-nnn`, `PARKED`.

---

## Shapes

**Shape.** A quiver with relations up to relabelling its vertices, at one of
four levels of detail (`quivermutation/shapeKeys.py`):

| level | keeps |
|---|---|
| **L0** | the underlying undirected multigraph |
| **L1** | the quiver, parallel arrows included |
| **L2** | the quiver and its **relation skeleton**: each relation's kind (zero, commutativity, other) and path lengths, on the vertices it runs through |
| **L3** | the algebra as presented, up to relabelling, parallel-arrow naming and the sign gauge |

**Bucket.** The Weisfeiler–Lehman hash of a level's graph. Isomorphic shapes
share a bucket; so, rarely, do non-isomorphic ones, which is why a bucket is
resolved into **keys** by an exact isomorphism test (`ShapeIndex`).

**Label-exact.** Equal with the labels as they stand: `search.quiverKey`,
`fingerprint.canonicalKey`. Right inside one walk, where labels do not move
(F-049); blind to two walks reaching one quiver under different labels.

**Shape atlas.** The census of every quiver the walks out of a set of LNAs
reach (`batch.py atlas`), read by `atlas.py`. H-022.

**Hub.** A shape reached from many classes. **Bridge.** A shape reached from
two or more orbits the classification already puts in one class.
**Return rate.** Of the starts reaching a shape, the share whose walk goes on
from it to a line other than the start.

**Candidate merge.** An L3 shape reached from two classes. It is a merge only
once `shapeAtlas.replay` has re-run both paths under the Coxeter guard and
found the ends isomorphic.

---

## Equivalences that save work

Every symmetry below makes two things the same thing. A run that treats them as
different does the work twice, and -- as E-049 found for the free move -- may
give the two different answers, which is worse. When you build an instrument,
go down this list and say for each one whether it is quotiented out.

| equivalence | what it identifies | kind | used by | not yet used by |
|---|---|---|---|---|
| **free move** (F-028) | an LNA and the same LNA with a two-arrow relation added or removed | derived | `derivedOrbits`, `coverage`, the quipu theorem's naming (F-003), the reduced and shared walks, the census (E-049, E-050) | the plain walk, still the sampler's default; the sampler's *draws* (on purpose: the rate is over all LNAs) |
| **relation dual** (F-026) | `45` at offset `o` and `504` at offset `n - 7 - o`; any row and its mirror | derived; the moves are closed under it | the rule table (`closeUnderDual`), edge moves, double mutation, the core census (one of each mirror pair, E-049) | `derivedOrbits` and the sampler; the orbit cache F-051 proposes |
| **move orbit** (F-051) | every placement in one closed forward orbit | move set | the shared walk's closed-orbit cache (E-050) | the plain and reduced walks, and the sampler unless `--walk shared` |
| **the class of a walk** (E-050) | every row a walk passes through, in both directions | derived | the shared walk's union-find, including walks that capped (E-051) | anything run with `--jobs` above 1, which splits it per worker |
| **reflection pair** (F-053) | a core at `o` and at `s(c) - o`, e.g. `45@o` and `45@(n - 8 - o)` | move set, reduced walk | the shared walk, once one of the pair's walks has closed or capped (E-051) | anything that asks both offsets of a pair in separate processes |
| **same length, another ledger** (E-051) | a row's verdict in any census of its length, whatever the catalogue | none: the same question | the census, unless `--no-reuse` | the sampler |
| **vertex labels** (F-049) | nothing: labels do not move under mutation | exact | `fingerprint` | -- |
| **parallel-arrow naming** (F-049) | permutations within a bundle | exact | `fingerprint.canonicalKey` | -- |
| **sign gauge** (F-050) | `p` and `-p` in a relation | exact | `fingerprint.canonicalKey` | -- |
| **tree orientation** (F-036) | every orientation of a relation-free tree | mutation | `reflections`, the hereditary form | -- |
| **class-preserving operations** (F-014) | the exchanges at the first and last foot | derived | `nakayama`, `quipuForms` | -- |

**The free move and the census, worked through.** `245` at offset 0 and `45` at
offset 1 are one LNA up to a relation of two arrows, so one derived class.
Before E-049 the census ran both, and the plain walk -- which could delete the
relation but never add it -- gave some such pairs **different** verdicts: at
`n = 11`, `2404@0` reaches an almost separate row in nine steps while `404@1`
has no move at all. The derived truth is that both are inside. The reduced walk
gives both one state, so one verdict, and its catalogue asks it once. It is
not free: the reduced walk costs more per placement than the two placements
cost together under the plain walk, so the gain is in what is placed, not in
time. The saving in time came from the next step: the **shared walk** (E-050)
remembers every class it settles, so the alias, the mirror and every row the
walk passed through are answered for free, and it reaches the reduced walk's
verdicts at a ninth of the plain census's cost.

**Strict mirror (of a placement).** In the census of H-021: the mirror of `c@p`
lies in an orbit whose held offsets do not include `p`. The *loose* reading counts
a mirror held by the orbit of `c@p` itself; *strict2* also counts an orbit that
holds the mirror of `c@p` and some `c@q`, `q != p`. False for every clean pairing
by construction. E-058.

**Gate / guard (in the H-015 audits).** *Gate* is `mutationIsPossibleAtVertex`
(delegating to `procedure.isMutable`); *guard* is the check that the Coxeter key
of the reduced child equals the parent's. Distinct from each other; "the guard
never fires" means every gate-admitted child kept its key. E-057, E-059.

**Shortfall (overhang) of a pairing core.** For a core that pairs at length `n`
by a reflection `o <-> s - o`, `d = hi - s`, `hi` the last offset with a row.
When the outside block of the slide is interior, `d` is the H-020 tail minus
head. E-062.

**Odd-n effect.** For the 7 cores `344 366 4044 4403 4404 4405 4605`, pairing by
a reflection holds at every even n from 12 to 18 and fails at 13, 15, 17, where
the folded offsets are equal-size singleton orbits. E-061.

**Orbit-plus-mirror class.** The partition of a core's offsets in which two orbits are joined when one holds the mirror of an offset of the other. Compared with the Coxeter-key partition over the `--max-word 4` catalogue in E-066: it refines the key everywhere tested, and equals it in all but the parity-merged cores.

**Drift chain.** For the family `33x`, the double mutation sends `33x@o` to `33(x-1)@(o+1)`; the label `c = x + o` is constant along the chain `S_c`, and the self-dual seed `333` identifies `c` with `n - c` (E-067).

**Staircase (of double mutations).** The shortest move sequence `3a@o -> 3a@(o+2)` found in round 013 (E-082): add a two-arrow spectator, one rule or `[2,2]` double move, then double mutations `[t,t]` for t = a-1 down to 3, a - 1 moves in all (a = 5..12).

**Class label `J` (of an orbit).** For a closed orbit, the set of offsets `o'` of the self-dual word `333` placed in it, which come in pairs `{j, n-6-j}`. At n = 12..17 the `444` orbit has `J = {0, n-6}` and the small `235/255/455` orbit has `J = {1, n-7}`; the class of `3x` is `x - 4`. A name for a table over words (E-090), not an invariant.

**Lemma R.** The double mutation at the middle relation of four consecutive relation starts of lengths `a, b, b, d` (3 <= a <= b, d >= b) gives `(a-1, b, d+1)`, and `(a,b,b) -> (a-1,b)` with no fourth: `444 -> 34`, `3334 -> 35`. Checked against the rewrite engine over a bounded range (E-090), not proved.

**Split word** (relative to an orbit `S`). A word, read as a core, whose placements lie partly in the row set `S` and partly outside it (E-093: among 4-letter words with a 4 and at least 4 placements, 6..18 words at n = 12..17 are split across the `444` orbit, each with exactly one placement in it). A *merged* word has all placements in one orbit, so it is never split.

**Long-sided square (rejecting parent).** The shape found at every rejecting parent of the guarded walks at n = 5..7 (E-099): the mutated vertex v has one outgoing arrow v -> e and there is a relation between two paths from one vertex ending x, v, e (distinct x). The strict A5 square (arrows a>b, a>c, b>v, c>v, v>e) is only 767 of 1 123 at n = 6; "A5-shaped" in E-086 and E-097 reads as this shape.

**Cycle member** (informally "cord member" in E-089, E-094, E-101 and the scripts; not a quipu cord). A reached algebra with at least n arrows and no parallel arrows, so its quiver has an undirected cycle; every one found carries a sum (commutativity) relation. See E-103.

**D' reject** (E-107). A gate-admitted rejecting step at a vertex v with two outgoing arrows where the kernel element commutes into one arrow and is killed into the other by a monomial (zero) relation ending through v; reached by guarded class-0 walks at n = 8, not at n <= 7. A description of 61 cases, not a theorem.

**Half-W / loose pendants** (E-115). The two shapes of `Gamma_i` for the out-degree 2 pairs with `J_b1`, `J_b2` both nonzero and `J = 0`: half-W is two edges with `p1 b1 = p2 b1 != 0` where `b2` kills only one of the two paths; loose pendants are two edges joined only through ground. Neither has a circuit.

**Circuit graph `Gamma_i`** (E-112). For a source vertex i and a mutation vertex v: vertices are the nonzero classes of `e_i A e_{t b}` (one copy per out-arrow b of v), one edge per class of `e_i A e_v` joining its products with the out-arrows, a zero product being an edge to a "ground" vertex. For monomial and two-term relations, `ker g_i != 0` iff it has a circuit (balanced, if scalars differ from 1); rule W is its length-2 ground-path case.

**Free-end strip** (E-114). Deleting a vertex of the run of K free vertices at one end of an LNA (left of every relation or right of every relation); for K >= 3 the class of the image at length n - 1 depends only on the class of the source at n = 8, 9, 10.

**D(i)** (E-199). The full subquiver on the vertices reachable from a vertex i, i included. Step 7 of the mutation (Oppermann's kernel) only sees D(i); it is the repo's range of validity when D(i) is acyclic.

**CyclicQuiverWarning** (E-198). Warning from `arrowPaths` (`cartanMatrix`, `isInIdeal`, `_minimalGenerators`) on a quiver with a loop or an oriented cycle, where the vertex-simple `allPathsBetween` can be wrong (E-193); the value is unchanged.

**q_S, discriminant form of C + C^T** (E-265). For the Cartan matrix C of an LNA, S = C + C^T (even, diagonal 2); q_S is the finite quadratic form x -> x^T S x mod 2 on A = S^-1 Z^n / Z^n, |A| = |det S|. It is invariant under C -> P^T C P (P in GL_n(Z)), so a difference in q_S shows two Cartan matrices are not Z-congruent. It separates 7 of the 8 pairs of E-259 that the det, signature and SNF(xC + C^T) probes could not (the eighth, the n = 12 group of 140, is separated by a Phi-commutant isometry search instead, E-269; on periodic groups q_S adds nothing beyond signature, E-270).

**(H1w), (C)** (E-322). (H1w): every Theta letter with a linear term in its differential has a pivot (a non-Theta letter with nonzero coefficient, in no other Theta letter's linear part, pivots distinct); this is the part of E-319's (H1) that Lemmas 1-2 use. (C): w(p) > w(b) for every non-A letter p from i and every degree-0 arrow b from i, for a positive homogeneous weight w; under (C) a vertex shift at i makes every kM letter positive, so (LF) holds.

**refuseNonTilting** — opt-in flag (default off) of `mutationSearchDepthFirst` / `linesReachedFrom`: also refuses a gate-admitted, key-kept step whose mutation is not tilting at the vertex (J != 0, `isTiltingAtVertex` false). Refuses all 50 crossings of E-323 and the 19 audited F-010 J != 0 steps of E-316; prunes no recorded F-041 merge at n = 8, 9.

**X_a** — SNF(aC + C^T) = coker(Phi - a) of the Cartan matrix C with Coxeter matrix Phi; a Z-congruence invariant (X_1 = SNF(S)). Gives no partition finer than SNF(S) on LNAs n = 8..12 except X_2 at 5 groups (E-324).

**two-shift certificate** — finite exact proof that a finite-dimensional algebra is not fractionally Calabi-Yau: at one power m of the Nakayama functor nu, two objects X, Y return as nu^m X ~ X[c], nu^m Y ~ Y[c'] with c != c'; then nu^a ~ [b] would force c a = c' a (E-346).

- **S_pc / S_w** (H-033, E-391): readings of the nu-return rule from the K0 eigen-pieces. S_pc: each primary piece carries one rate (false at N_16(7)); S_w: shared pieces are wildcards (equals D by an identity, not independent evidence).

- **slope of a nu-periodic object** (H-033, E-393): Y has slope q/p if nu^p Y ~ Y[q] (p >= 1), nu the Serre functor of D^b(mod A). **Lemma O:** objects of different slopes are Hom^*-orthogonal when gl.dim A is finite; so a nonzero object has at most one slope. **non-family uniserial:** a uniserial in neither of D's two K0 families (E-375's "O-only" / "K0-mixed").

- **upper / lower Serre dimension** (uSdim, lSdim; H-033, E-400): Elagin-Lunts Def. 5.3, the limsup / liminf growth rate of Hom(G, S^m G') degrees. For A of finite global dimension, uSdim = lim -lo(nu^k A)/k, lSdim = lim -hi(nu^k A)/k; every slope of a nu-periodic object lies in [lSdim, uSdim].

- **direction lemma** (E-414): for X exceptional (End = k) and not nu-periodic, if X has a certificate map of one direction with cone of slope s', no map X -> nu^{jp}X[-jq] has a cone of slope s' (a certificate has exactly one direction). **Exceptional-cycle twist** (E-415, Theorem T): when nu^p1[-q1] = T_E^{-1} for the twist T_E along an exceptional cycle E_0..E_{p-1}, the certificate is the natural triangle T X -> X -> C_X.
