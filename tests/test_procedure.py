"""The mutation procedure on linear combinations, against the model it replaced.

`procedure` is the procedure of arXiv:2112.08129 with relations as `arrowPaths`
combinations: the coefficients come out of the steps rather than being guessed
back from a set of paths, and the paths name the arrows they run along rather
than only the vertices they pass through.  It is what
`mutation.quiverMutationAtVertex` and `reduction.reducePathAlgebra` now run.

The relations the steps produce are therefore written over `(tail, head, key)`
arrows, and the assertions below read them back with `arrowPaths.projectPath`
where a vertex sequence is the clearer thing to write down.  What the projection
*cannot* say is in `tests/test_parallel_arrows.py`.

Three things are worth pinning, and they are different things:

* that it gives what the set-of-paths implementation gave, on everything that
  implementation was trusted for -- which is what makes replacing it safe;
* that the coefficients it produces are the ones the paper's steps call for, on
  a worked example small enough to read;
* that its admissibility condition -- now the search's gate -- allows
  everything its stricter predecessor did and more, and that nothing it newly
  allows moves the Coxeter polynomial.
"""

import collections
import contextlib
import io
from fractions import Fraction

import pytest
import sympy

import networkx as nx

import quivermutation as qm
from quivermutation import nakayama as nk
from quivermutation import procedure as pr
from quivermutation import relationAlgebra as ra
from quivermutation import arrowPaths as ap
from helpers import path_algebra, quiet


def shape(pathAlg):
    """A hashable form of a path algebra: its arrows and its relation sets."""
    arrows = tuple(sorted((a[0], a[1]) for a in pathAlg.quiver.edges()))
    rels = tuple(sorted(tuple(sorted(tuple(p) for p in rel)) for rel in pathAlg.rels))
    return arrows, rels


# -- the steps, read off a small example ----------------------------------

def test_the_steps_produce_the_coefficients_the_paper_asks_for():
    """A_4 with 1 -> 2 -> 3 -> 4 = 0, mutated at 3.

    Vertex 3 has one arrow out (to 4) and one in (from 2), and one relation
    starts at 3 -- none, here -- so the steps that fire are 1, 2, 4 and 6:

    * step 1 composes 2 -> 3 and 3 -> 4 into 2 -> 4;
    * step 2 flips 3 -> 4 to 4 -> 3;
    * step 4 turns the arrow 2 -> 3 into the relation (2, 4, 3) = 0, a sum over
      the single arrow out of 3;
    * step 6 extends the relation 1 -> 4 through the new composite, giving
      (1, 2, 4) = 0.

    The coefficients are all 1 here because each sum has one term; the point of
    the test is that the *paths* are right and no relation arrives with a
    coefficient the model cannot express.
    """
    algebra = nk.LinearNakayamaAlgebra(4, "30")
    quiver, relations = pr.mutateAtVertex(algebra.quiver, pr.relationsFrom(algebra), 3)

    assert sorted(quiver.edges()) == [(1, 2), (2, 4), (4, 3)]
    asWritten = {tuple(sorted((tuple(ap.projectPath(path)), coefficient)
                              for path, coefficient in r.items()))
                 for r in relations}
    assert asWritten == {(((1, 2, 4), 1),), (((2, 4, 3), 1),)}


def test_step_five_is_a_difference_not_a_sum():
    """`rbar alpha* = r / alpha` is a relation with a minus sign in it.

    A_5 with 1 -> 2 -> 3 = 0 and 3 -> 4 -> 5 = 0, mutated at 3: the relation
    out of 3 becomes the arrow 3 -> 5, the arrow 3 -> 4 flips to 4 -> 3, and
    step 5 says (4, 3, 5) equals the part of the relation beginning with
    3 -> 4, which is the path (4, 5).  So the relation is (4, 3, 5) - (4, 5),
    and reading it as a sum would be a different relation.
    """
    algebra = nk.LinearNakayamaAlgebra(5, "202")   # relations 1 -> 3 and 3 -> 5
    quiver, relations = pr.mutateAtVertex(algebra.quiver, pr.relationsFrom(algebra), 3)

    def projected(relation):
        return {tuple(ap.projectPath(path)): coefficient
                for path, coefficient in relation.items()}

    stepFive = [projected(r) for r in relations
                if sorted(projected(r)) == [(4, 3, 5), (4, 5)]]
    assert stepFive, [sorted(projected(r).items()) for r in relations]
    assert stepFive[0][(4, 3, 5)] == -stepFive[0][(4, 5)]


# -- agreement with the implementation it replaced ------------------------

@pytest.mark.parametrize("length", [4, 5, 6])
def test_it_agrees_with_the_set_of_paths_procedure_on_every_lna(length):
    """One mutation at every admissible vertex of every LNA of the length.

    Gated on `mutationIsPossibleAtVertex`, the stricter condition, so both are
    compared on exactly the mutations the published classification used.
    """
    checked = 0
    for algebra in nk.LinearNakayamaAlgebra.allOfLength(length):
        relations = pr.relationsFrom(algebra)
        for vertex in range(1, length + 1):
            if not quiet(qm.mutationIsPossibleAtVertex, algebra, vertex):
                continue
            quiver, mutated = pr.reduce(
                *pr.mutateAtVertex(algebra.quiver, relations, vertex))
            assert shape(pr.toPathAlgebra(quiver, mutated)) == shape(
                quiet(qm.reducePathAlgebra, quiet(qm.quiverMutationAtVertex, algebra, vertex))
            ), (algebra, vertex)
            checked += 1
    assert checked > 0


@pytest.mark.slow
@pytest.mark.parametrize("length", [7, 8])
def test_it_agrees_with_the_set_of_paths_procedure_further_out(length):
    test_it_agrees_with_the_set_of_paths_procedure_on_every_lna(length)


def test_the_coefficients_survive_a_chain_of_mutations():
    """A walk keeps its coefficients rather than guessing them again each step.

    `toPathAlgebra` records them on the algebra and `relationsFrom` reads them
    back, so three mutations in a row are exact throughout.  The cache is
    checked against the relation sets, so editing `rels` behind its back falls
    back to the guess rather than going stale.
    """
    algebra = nk.LinearNakayamaAlgebra(6, "3030")
    walked = quiet(qm.quiverMutationAtVertices, algebra, [4, 1, 2])
    assert walked.arrowRels is not None
    assert ap.projectToPathSets(walked.arrowRels) == walked.rels
    assert walked.relCombinations is not None
    assert [ra.toPathSet(c) for c in walked.relCombinations] == walked.rels

    walked.rels = [[[1, 2, 5]]]
    assert pr.relationsFrom(walked) == [
        ap.combination([ap.liftPath(walked.quiver, [1, 2, 5])])]


def test_the_opposite_algebra_keeps_the_coefficients_and_the_arrow_names():
    """Left mutation goes through the opposite algebra, which must not lose signs.

    Nor arrow names: `(tail, head, key) -> (head, tail, key)` is injective, so a
    parallel pair reverses to a parallel pair and the relation survives.  Without
    that, no algebra with parallel arrows could be left-mutated at all.
    """
    quiver = path_algebra([(1, 2), (1, 3), (2, 4), (3, 4)]).quiver
    relations = [ap.combination([(ap.liftPath(quiver, [1, 2, 4]), 1),
                                 (ap.liftPath(quiver, [1, 3, 4]), -1)])]
    opposedQuiver, opposed = pr._opposite(quiver, relations)
    assert sorted(opposedQuiver.edges()) == [(2, 1), (3, 1), (4, 2), (4, 3)]
    assert opposed == [ap.combination([(ap.liftPath(opposedQuiver, [4, 2, 1]), 1),
                                       (ap.liftPath(opposedQuiver, [4, 3, 1]), -1)])]


# -- the reduction --------------------------------------------------------

def test_the_note_after_step_seven_substitutes_rather_than_deletes():
    """A relation with a path of length one removes that arrow from the quiver.

    `alpha + p = 0` says `alpha = -p`, so the arrow goes and every path through
    it is rewritten.  Here 1 -> 4 is a single arrow in a relation with the path
    1 -> 2 -> 3 -> 4, so the arrow goes and the relation on 1 -> 4 -> 5 becomes
    one on 1 -> 2 -> 3 -> 4 -> 5.
    """
    quiver = path_algebra([(1, 2), (2, 3), (3, 4), (1, 4), (4, 5)]).quiver
    lift = lambda path: ap.liftPath(quiver, path)
    relations = [
        ap.combination([(lift([1, 4]), 1), (lift([1, 2, 3, 4]), 1)]),
        ap.combination([(lift([1, 4, 5]), 1)]),
    ]
    reducedQuiver, reduced = pr.reduce(quiver, relations)
    assert (1, 4) not in list(reducedQuiver.edges())
    assert ap.projectToPathSets(reduced) == [[[1, 2, 3, 4, 5]]]


def test_the_note_refuses_a_replacement_containing_its_own_arrow():
    """`a = a b c` (a 2-cycle on 1, 2) is not a Tietze move: raise, do not loop or drop."""
    quiver = nx.MultiDiGraph()
    a, b, c = quiver.add_edge(1, 2), quiver.add_edge(2, 1), quiver.add_edge(1, 2)
    a, b, c = (1, 2, a), (2, 1, b), (1, 2, c)
    relations = [ap.combination([((a,), 1), ((a, b, c), -1)]),
                 ap.combination([((b, c, b), 1), ((b, a, b), 1)])]
    with pytest.raises(pr.SelfReferentialNoteError):
        pr.reduce(quiver, relations)


def test_the_note_refuses_where_the_old_drop_was_wrong():
    """`a = a b a` alone: `a b` is idempotent, so dropping `a` loses dimension.  Raise."""
    quiver = nx.MultiDiGraph()
    a, b = (1, 2, quiver.add_edge(1, 2)), (2, 1, quiver.add_edge(2, 1))
    with pytest.raises(pr.SelfReferentialNoteError):
        pr.reduce(quiver, [ap.combination([((a,), 1), ((a, b, a), -1)])])


def test_the_note_sets_an_arrow_to_zero_when_a_monomial_kills_its_cycle():
    """`a = a x y` with `x y x = 0`: `a = a (x y)^2 = 0`, so the answer is kQ/(a, x y x).

    This is the self-referential case the old drop got right (referee, round
    153); the guard decides it exactly instead of raising.
    """
    quiver = nx.MultiDiGraph()
    a = (1, 2, quiver.add_edge(1, 2))
    x = (2, 3, quiver.add_edge(2, 3))
    y = (3, 2, quiver.add_edge(3, 2))
    relations = [ap.combination([((a,), 1), ((a, x, y), -1)]),
                 ap.combination([((x, y, x), 1)])]
    reducedQuiver, reduced = pr.reduce(quiver, relations)
    assert sorted(reducedQuiver.edges()) == [(2, 3), (3, 2)]
    assert [sorted(r) for r in reduced] == [[(x, y, x)]]


def test_minimality_is_decided_over_the_ideal_not_by_containment():
    """A relation the others imply is dropped even with no path in common.

    `1 -> 2 -> 4 = 1 -> 3 -> 4` and `1 -> 2 -> 4 = 0` together imply
    `1 -> 3 -> 4 = 0`, which shares no path with either.  A syntactic test for
    a subrelation cannot see that; reducing against a basis of the ideal can.
    """
    quiver = path_algebra([(1, 2), (1, 3), (2, 4), (3, 4)]).quiver
    lift = lambda path: ap.liftPath(quiver, path)
    commutativity = ap.combination([(lift([1, 2, 4]), 1), (lift([1, 3, 4]), -1)])
    oneIsZero = ap.combination([(lift([1, 2, 4]), 1)])
    theOther = ap.combination([(lift([1, 3, 4]), 1)])
    _, reduced = pr.reduce(quiver, [commutativity, oneIsZero, theOther])
    assert len(reduced) == 2, ap.projectToPathSets(reduced)
    assert ap.isInIdeal(quiver, reduced, theOther)


# -- admissibility --------------------------------------------------------

def strictlyMutable(pathAlg, vertex):
    """The admissibility gate the search used before `procedure.isMutable`.

    Kept here, in a test, because it is the thing that was replaced and the
    only way to say what replacing it changed.  It was two tests of one idea,
    in two places, and both were the *strict* reading -- a vertex is refused as
    soon as **one** arrow out of it kills a nonzero path, where the paper's
    theorem refuses it only when a path dies against **every** arrow:

    * `mutation.mutationIsPossibleAtVertex` walked the relations and refused the
      vertex on any minimal zero relation whose last arrow left it and whose
      truncation was not itself written as a relation;
    * `search.mutationSearchDepthFirst` then counted, for every predecessor `v`
      and every arrow `i -> w`, the paths `v -> i` against the paths `v -> w`,
      and refused the vertex if any arrow lost one.

    Both also decided "nonzero" syntactically -- a zero relation written inside
    the path, or a path count up to the commutativity relations -- where the
    replacement decides it over the ideal.
    """
    if not bool(pathAlg.out_arrows(vertex)):
        return False
    if any(arrow[2] > 0 for arrow in pathAlg.arrows()):
        return False
    allRels = quiet(qm.allRelsInPathAlgebra, pathAlg)
    for rel in allRels:
        if len(rel) == 1 and rel[0][-2] == vertex and [rel[0][:-1]] not in allRels:
            return False
    successors = list(pathAlg.quiver.successors(vertex))
    for source in nx.dfs_preorder_nodes(nx.reverse(pathAlg.quiver), vertex):
        intoVertex = quiet(qm.numberOfPathsUpToRels, pathAlg, source, vertex)
        for target in successors:
            if intoVertex > quiet(qm.numberOfPathsUpToRels, pathAlg, source, target):
                return False
    return True


@pytest.mark.parametrize("length", [4, 5, 6])
def test_on_an_lna_the_gate_and_its_predecessor_agree(length):
    """Every vertex of a line has one arrow out, which is where they coincide.

    Which is why the switch does not touch the classification's first step: the
    LNAs it starts from are lines, and the two criteria part company only once a
    mutation has made a vertex branch.
    """
    for algebra in nk.LinearNakayamaAlgebra.allOfLength(length):
        relations = pr.relationsFrom(algebra)
        for vertex in range(1, length + 1):
            assert pr.isMutable(algebra.quiver, relations, vertex) is strictlyMutable(
                algebra, vertex), (algebra, vertex)


@pytest.mark.parametrize("length", [5, 6])
def test_the_gate_allows_more_than_its_predecessor_and_keeps_the_class(length):
    """The switch only ever permits more, and never permits something wrong.

    The first half is a statement about the two criteria: after a mutation a
    vertex can have several arrows out, and there the predecessor refused as
    soon as one of them killed a nonzero path.  Every disagreement must be in
    that direction, and at a branching vertex.

    The second half is the part that matters, and is why R-005 exists. The
    paper's criterion rules mutation *out*; it does not rule it *in*, since the
    real condition is on the algebra and is not equivalent to any condition on
    the quiver. So a mutation this gate newly allows could in principle fail to
    be a derived equivalence, and the Coxeter polynomial would move across it.
    It does not, anywhere here.
    """
    tally = collections.Counter()
    for algebra in nk.LinearNakayamaAlgebra.allOfLength(length):
        relations = pr.relationsFrom(algebra)
        for first in range(1, length + 1):
            if not pr.isMutable(algebra.quiver, relations, first):
                continue
            quiver, mutated = pr.reduce(*pr.mutateAtVertex(algebra.quiver, relations, first))
            here = pr.toPathAlgebra(quiver, mutated)
            base = sympy.expand(quiet(qm.coxeterPoly, here).as_expr())
            for second in sorted(quiver.nodes):
                wasAllowed = strictlyMutable(here, second)
                # `allowParallelArrows = False`, because that is the gate this
                # comparison is about: `strictlyMutable` refuses a quiver with a
                # parallel pair outright, so leaving it on would mix F-016's
                # difference together with the one naming the arrows made.
                isAllowed = pr.isMutable(quiver, mutated, second,
                                         allowParallelArrows = False)
                if wasAllowed == isAllowed:
                    continue
                assert (wasAllowed, isAllowed) == (False, True), (algebra, first, second)
                assert len(set(quiver.successors(second))) > 1, (algebra, first, second)
                onward = pr.toPathAlgebra(*pr.reduce(
                    *pr.mutateAtVertex(quiver, mutated, second)))
                assert sympy.expand(quiet(qm.coxeterPoly, onward).as_expr()) == base, (
                    algebra, first, second)
                tally['newly allowed'] += 1
    assert tally['newly allowed'] > 0


def test_step_seven_finds_the_relation_the_old_implementation_missed():
    """The two cases at n = 7 where the set-of-paths procedure lost a relation.

    Step 7 is an iff over coefficients that are themselves paths, so the
    relations out of `i*` are the whole kernel -- not only the combinations of
    the arrows `r-bar`.  Reading it the narrow way loses relations, and these
    are the smallest cases found where it does: three mutations out of an LNA of
    length 7.  Research R-007 and F-015.

    `2;5;6;7 = 0` is the relation in question, and it is *not* in the ideal the
    old answer generated -- so the two were different algebras, not two
    presentations of one.  Nothing that was being checked caught it: both
    answers have the same Coxeter polynomial, both come back under a left
    mutation at the same vertex, and both reach the quipu the theorem names.
    """
    for name in ("40030", "44030"):
        algebra = nk.LinearNakayamaAlgebra(7, name)
        quiver, relations = algebra.quiver, pr.relationsFrom(algebra)
        for vertex in (1, 4, 2):
            quiver, relations = pr.reduce(*pr.mutateAtVertex(quiver, relations, vertex))
        reached = pr.toPathAlgebra(quiver, relations)
        assert [2, 5, 6, 7] in reached.rels[0] or any(
            [2, 5, 6, 7] in rel for rel in reached.rels), (name, reached.rels)
        # and it is a relation the paper's step 7 requires, not a consequence of
        # the others: dropping it leaves an ideal it is not in
        theOne = ap.combination([ap.liftPath(quiver, [2, 5, 6, 7])])
        others = [r for r in relations
                  if ap.projectToPathSets([r]) != [[[2, 5, 6, 7]]]]
        assert not ap.isInIdeal(quiver, others, theOne), name


# Fosse's two printed step-7 relations with a tail (2112.08129v2, Sect. 3 and
# Sect. 6, l. 873): (arrows, relations, vertex, the printed path that is zero).
_PRINTED_TAILS = [
    ([(1, 2), (2, 3), (3, 4), (3, 5), (4, 6), (5, 6), (6, 7)],
     [[(1, 2, 3)], [(3, 4, 6), (3, 5, 6)], [(4, 6, 7)], [(5, 6, 7)]], 3, [3, 6, 7]),
    ([(1, 2), (2, 3), (3, 4), (4, 5), (5, 6)],
     [[(1, 2, 3, 4)], [(2, 3, 4, 5)], [(3, 4, 5, 6)]], 1, [1, 4, 5]),
]


def _printedPathIsZero(arrows, rels, vertex, printed):
    quiver, relations = pr.reduce(*pr.mutateAtVertex(
        path_algebra(arrows, rels).quiver, pr.relationsFrom(path_algebra(arrows, rels)), vertex))
    return ap.isInIdeal(quiver, relations, ap.combination([ap.liftPath(quiver, printed)]))


def test_step_seven_docstring_matches_the_code_tails_are_the_papers(monkeypatch):
    """The module docstring on step 7 says what the code does (E-381, E-382).

    Until round 151 it said the paper's step 7 has trivial tails only; the
    paper's eps_r are paths t(r) -> l, and the code takes those tails.  Pinned
    three ways: the sentence is gone; the code derives both printed relations
    with a tail; and a step 7 restricted to tail-free paths (the misreading)
    loses them, so this test can fail.
    """
    assert "every `s_P` is trivial" not in pr.__doc__
    assert "l. 165" in pr.__doc__
    for arrows, rels, vertex, printed in _PRINTED_TAILS:
        assert _printedPathIsZero(arrows, rels, vertex, printed), printed
    real = pr._pathsOutOfMutatedVertex
    monkeypatch.setattr(pr, "_pathsOutOfMutatedVertex",
                        lambda q, i, t: [p for p in real(q, i, t) if len(p) == 1])
    for arrows, rels, vertex, printed in _PRINTED_TAILS:
        assert not _printedPathIsZero(arrows, rels, vertex, printed), printed


@pytest.mark.parametrize("length", [5, 6])
def test_step_seven_tails_are_carried_arrows_only(monkeypatch, length):
    """The docstring: under the cyclic-D(i) refusal a tail has no composite.

    Every tail step 7 reads back is checked to read arrow for arrow (a
    composite reads as two old arrows), at every gate-admitted vertex of every
    LNA of the length and of each child (two steps).
    """
    real = pr._inOldQuiver
    seen = collections.Counter()

    def checked(path, oldArrow):
        read = real(path, oldArrow)
        assert len(read) == len(path), (path, read)
        seen['tails'] += 1
        seen['long'] += len(path) > 0
        return read

    monkeypatch.setattr(pr, "_inOldQuiver", checked)
    for algebra in nk.LinearNakayamaAlgebra.allOfLength(length):
        for k1 in sorted(algebra.quiver.nodes):
            if not quiet(qm.mutationIsPossibleAtVertex, algebra, k1):
                continue
            child = quiet(qm.reducePathAlgebra, quiet(qm.quiverMutationAtVertex, algebra, k1))
            if not nx.is_directed_acyclic_graph(child.quiver):
                continue
            for k2 in sorted(child.quiver.nodes):
                if quiet(qm.mutationIsPossibleAtVertex, child, k2):
                    quiet(qm.quiverMutationAtVertex, child, k2)
    assert seen['long'] > 0


def test_reduce_against_pivots_is_a_normal_form():
    """Congruent combinations have the same residue (research E-087).

    The old reduction stopped at the first leading term that is not a pivot, so
    `a` and `b` below, congruent through the commutative square, kept different
    residues and step 7 of the mutation solved its kernel on them.
    """
    # abstract: a pivot column in the tail of a combination whose head is not a pivot
    pivots = {2: {2: 1, 3: -1}}
    assert ap.reduceAgainstPivots({0: 1, 2: 1}, pivots) == {0: 1, 3: 1}
    # a real ideal: 1 -> 2 -> 4 = 1 -> 3 -> 4 followed by 4 -> 5
    quiver = path_algebra([(1, 2), (1, 3), (2, 4), (3, 4), (4, 5)]).quiver
    lift = lambda path: ap.liftPath(quiver, path)
    square = ap.combination([(lift([1, 2, 4]), 1), (lift([1, 3, 4]), -1)])
    pivotRows = ap.idealBasis(quiver, [square], 1, 5)
    a = ap.combination([(lift([1, 2, 4, 5]), 1)])
    b = ap.combination([(lift([1, 3, 4, 5]), 1)])
    assert ap.isInIdeal(quiver, [square], ap.add(a, ap.negate(b)))
    assert ap.reduceAgainstPivots(a, pivotRows) == ap.reduceAgainstPivots(b, pivotRows)
    residue = ap.reduceAgainstPivots(a, pivotRows)
    assert not set(residue) & set(pivotRows)
    assert ap.reduceAgainstPivots(residue, pivotRows) == residue


# -- the Cartan congruence as an opt-in check on the rewrite (round 022) ----

# Parent 1 of the ten n = 8 class 2 steps of E-086/E-087 (key moved under the old
# `reduceAgainstPivots`): a = 1>2>7 and b = -1>5>6>7 are congruent modulo a
# relation that contains 1>5>7'.  Mutation at 3.
E085_ARROWS = [(1, 2, 0), (1, 5, 0), (2, 7, 0), (3, 1, 0), (4, 5, 0), (5, 6, 0),
               (5, 7, 1), (6, 7, 0), (7, 8, 0)]
E085_RELATIONS = [
    {((1, 2, 0), (2, 7, 0)): -1, ((1, 5, 0), (5, 6, 0), (6, 7, 0)): -1, ((1, 5, 0), (5, 7, 1)): 1},
    {((1, 5, 0), (5, 7, 1)): 1},
    {((3, 1, 0), (1, 2, 0)): 1},
    {((3, 1, 0), (1, 5, 0), (5, 6, 0)): -1},
    {((4, 5, 0), (5, 6, 0), (6, 7, 0)): -1, ((4, 5, 0), (5, 7, 1)): 1},
]


def _e085_parent():
    quiver = nx.MultiDiGraph()
    quiver.add_nodes_from(range(1, 9))
    for tail, head, key in E085_ARROWS:
        quiver.add_edge(tail, head, key=key)
    return quiver, [ap.combination(list(r.items())) for r in E085_RELATIONS]


def test_cartan_check_passes_on_the_e085_parent_and_catches_the_old_reduction(monkeypatch):
    """With the normal form the rewrite is congruent; with the head-only reduction it is not."""
    quiver, relations = _e085_parent()
    assert pr.cartanDiscrepancy(quiver, relations, 3,
                                *pr.mutateAtVertex(quiver, relations, 3)) == [[0] * 8] * 8
    pr.mutateAtVertex(quiver, relations, 3, checkCartan=True)

    def headOnly(comb, pivots):
        row = {k: Fraction(v) for k, v in comb.items()}
        while row:
            head = min(row)
            if head not in pivots:
                break
            factor, pivotRow = row[head], pivots[head]
            row = {k: row.get(k, Fraction(0)) - factor * pivotRow.get(k, Fraction(0))
                   for k in set(row) | set(pivotRow)}
            row = {k: v for k, v in row.items() if v != 0}
        return row
    monkeypatch.setattr(ap, 'reduceAgainstPivots', headOnly)
    with pytest.raises(pr.CartanCongruenceError):
        pr.mutateAtVertex(quiver, relations, 3, checkCartan=True)
    pr.mutateAtVertex(quiver, relations, 3)      # off by default: no error


def test_cartan_check_environment_switch_and_non_tilting_step(monkeypatch):
    """QM_CHECK_CARTAN=1 turns the check on; a step that is not tilting (E-080) fails it (E-095)."""
    algebra = path_algebra([(1, 2), (1, 3), (2, 4), (3, 4), (4, 5)],
                           rels=[[(1, 2, 4, 5), (1, 3, 4, 5)]])
    relations = pr.relationsFrom(algebra)
    monkeypatch.delenv('QM_CHECK_CARTAN', raising=False)
    pr.mutateAtVertex(algebra.quiver, relations, 4)
    monkeypatch.setenv('QM_CHECK_CARTAN', '1')
    with pytest.raises(pr.CartanCongruenceError):
        pr.mutateAtVertex(algebra.quiver, relations, 4)
    monkeypatch.setenv('QM_CHECK_CARTAN', '0')
    pr.mutateAtVertex(algebra.quiver, relations, 4)
