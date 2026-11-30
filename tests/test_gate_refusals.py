"""Round 141 (toolsmith): the two refusals owed since round 127 / 137.

(a) `mutation.isTiltingAtVertex` refuses (returns False) when a relation is illegal
    (`arrowPaths.isIllegalRelation`): research E-351's non-uniform relation abd + cd at 3
    returned True where Hom says not tilting.
(b) `procedure.isMutable` (the gate) and `isTiltingAtVertex` refuse when an oriented cycle lies
    upstream of the vertex: research E-329's bag (a:4>5, b:5>4, g:5>1, x1:1>2, x2:2>3 with ab, bagx1,
    at 1; the path bag dies against x1) was admitted by the library gate, refused by the exact gate
    (R-018).

A refusal is `False`, as every other refusal of the gate.  Each test has the control on which the
old answer was right, so a refusal that fired everywhere would fail.
"""
import warnings

import networkx as nx
import pytest

from quivermutation import arrowPaths as ap
from quivermutation import mutation
from quivermutation import procedure
from helpers import path_algebra


def _arrows(spec):
    q, names = nx.MultiDiGraph(), {}
    for name, (x, y) in spec.items():
        names[name] = (x, y, q.add_edge(x, y))
    return q, (lambda *ns: tuple(names[n] for n in ns))


def _e351(joint):
    q, A = _arrows({"a": (1, 2), "b": (2, 3), "d": (3, 5), "c": (4, 3)})
    rels = [{A("a", "b", "d"): 1, A("c", "d"): 1}] if joint else [{A("a", "b", "d"): 1}, {A("c", "d"): 1}]
    return procedure.toPathAlgebra(q, rels)


def test_e351_illegal_relation_refused_by_tilting_test():
    joint, split = _e351(True), _e351(False)
    assert any(ap.isIllegalRelation(joint.quiver, r) for r in procedure.relationsFrom(joint))
    assert mutation.isTiltingAtVertex(joint, 3) is False          # was True (E-351); Hom says not tilting
    assert mutation.isTiltingAtVertex(split, 3) is False          # legal presentation: J != 0, unchanged
    # The gate does not read relations for legality; it still says yes on the joint form (documented).
    assert mutation.mutationIsPossibleAtVertex(joint, 3) is True


def test_legal_acyclic_control_still_tilting():
    """The commutative square abd = acd: tilting at 4 (E-351's Hom YES control); no refusal fires."""
    pa = path_algebra([(1, 2), (1, 3), (2, 4), (3, 4), (4, 5)], rels=[[(1, 2, 4), (1, 3, 4)]])
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        assert mutation.isTiltingAtVertex(pa, 4) is True
        assert mutation.mutationIsPossibleAtVertex(pa, 4) is True


def _bag():
    q, A = _arrows({"x1": (1, 2), "x2": (2, 3), "a": (4, 5), "b": (5, 4), "g": (5, 1)})
    return q, [{A("a", "b"): 1}, {A("b", "a", "g", "x1"): 1}]


def test_e329_bag_cycle_upstream_refused_by_gate():
    q, rels = _bag()
    assert ap.hasCycleUpstream(q, 1)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", ap.CyclicQuiverWarning)
        assert procedure.isMutable(q, rels, 1) is False                       # exact gate: False
        assert procedure.isMutable(q, rels, 1, allowCycleAbove=True) is True  # the old library answer
        assert mutation.isTiltingAtVertex(procedure.toPathAlgebra(q, rels), 1) is False


def test_legal_monomial_cycle_upstream_refused_and_cycle_elsewhere_not():
    """A 3-cycle 4>5>6>4 with ca = 0 above 1 (relations all vertex-simple, so only the cycle refusal
    can fire), and the same algebra at 2 with the cycle moved below: 1 -> 2 -> 7 -> 8 -> 7 is
    not upstream of 1, so the cycle refusal does not fire there."""
    q, A = _arrows({"a": (4, 5), "b": (5, 6), "c": (6, 4), "g": (4, 1), "x1": (1, 2), "x2": (2, 3)})
    rels = [{A("c", "a"): 1}, {A("x1", "x2"): 1}]
    assert not any(ap.isIllegalRelation(q, r) for r in rels)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", ap.CyclicQuiverWarning)
        assert procedure.isMutable(q, rels, 1) is False
        assert procedure.isMutable(q, rels, 1, allowCycleAbove=True) is True
        assert mutation.isTiltingAtVertex(procedure.toPathAlgebra(q, rels), 1) is False
    q2, B = _arrows({"x1": (1, 2), "x2": (2, 3), "y": (3, 4), "u": (4, 5), "v": (5, 4)})
    rels2 = [{B("u", "v"): 1}, {B("v", "u"): 1}]          # the 2-cycle 4 <-> 5 is below 2 only
    assert not ap.hasCycleUpstream(q2, 2)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", ap.CyclicQuiverWarning)
        assert procedure.isMutable(q2, rels2, 2) is True


def test_hasCycleUpstream():
    q, _ = _arrows({"a": (1, 2), "b": (2, 1), "c": (2, 3), "d": (3, 4)})
    assert ap.hasCycleUpstream(q, 1) and ap.hasCycleUpstream(q, 3) and ap.hasCycleUpstream(q, 4)
    q2, _ = _arrows({"c": (2, 3), "d": (3, 4), "a": (4, 5), "b": (5, 4)})
    assert not ap.hasCycleUpstream(q2, 2) and not ap.hasCycleUpstream(q2, 3)
    assert ap.hasCycleUpstream(q2, 4)
    q3 = nx.MultiDiGraph([(1, 1), (1, 2)])
    assert ap.hasCycleUpstream(q3, 2)
