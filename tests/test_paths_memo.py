"""The `allPathsBetween` memo inside `arrowPaths.cartanMatrix` (round 147) changes no answer.

`cartanMatrix` memoises the path lists for the one quiver it is working on,
which halves the cost of a key-guarded walk at n = 12.  What is pinned here:
on every node of a small guarded walk (non-monomial relations and parallel
arrows included), the memoised matrix equals the one built pair by pair with
no memo; the memo is gone after the call, also when the call raises; and a
caller that mutates the returned list does not change the memo.
"""

import copy

import pytest

from quivermutation import arrowPaths as ap
from quivermutation import fingerprint, procedure, search
from quivermutation import nakayama as nk


def _unmemoised(quiver, relations):
    vertices = sorted(quiver.nodes)
    assert ap._pathsMemo is None
    return [[ap.homDimension(quiver, relations, s, t) for s in vertices] for t in vertices]


def _walkNodes(name, depth):
    nodes = []
    start = nk.LinearNakayamaAlgebra.fromClassName(name)
    search.mutationSearchDepthFirst(copy.deepcopy(start), depth, printOutput = False,
                                    visitor = lambda A, path: nodes.append(copy.deepcopy(A)),
                                    visited = fingerprint.Visited())
    return nodes


def test_memoised_cartan_equals_pairwise_on_a_walk():
    nodes = _walkNodes("30300", 3)
    nonMonomial = parallel = 0
    for A in nodes:
        relations = procedure.relationsFrom(A)
        nonMonomial += not ap.isMonomial(relations)
        parallel += any(len(A.quiver[a][b]) > 1 for a, b in A.quiver.edges())
        assert ap.cartanMatrix(A.quiver, relations, exact = True) == _unmemoised(A.quiver, relations)
        assert ap._pathsMemo is None
    assert len(nodes) > 20 and nonMonomial > 0


def test_memo_cleared_when_the_call_raises(monkeypatch):
    A = nk.LinearNakayamaAlgebra.fromClassName("30300")
    relations = procedure.relationsFrom(A)

    def boom(*args):
        raise RuntimeError("planted")
    monkeypatch.setattr(ap, "homDimension", boom)
    with pytest.raises(RuntimeError):
        ap.cartanMatrix(A.quiver, relations, exact = True)
    assert ap._pathsMemo is None


def test_returned_list_is_a_copy():
    A = nk.LinearNakayamaAlgebra.fromClassName("30300")
    q = A.quiver
    s, t = min(q.nodes), max(q.nodes)
    ap._pathsMemo = (q, {})
    try:
        first = ap.allPathsBetween(q, s, t)
        first.append("junk")
        assert ap.allPathsBetween(q, s, t) == ap._allPathsBetween(q, s, t)
    finally:
        ap._pathsMemo = None
