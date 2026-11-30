"""The mutation procedure in the set-of-paths model.

The procedure itself is `procedure`, which runs on linear combinations of
paths; this module is its face for everything that speaks `PathAlgebra` and
`rels` -- the search, the tables, the naming.  `quiverMutationAtVertex` and
`leftQuiverMutationAtVertex` delegate,  `quiverMutationAtVertices` composes
them with `reduction.reducePathAlgebra` after each step, and results carry
their coefficients so a chain of mutations does not lose them.

`mutationIsPossibleAtVertex` is the admissibility condition, and delegates to
`procedure.isMutable`, which is the paper's criterion read exactly.  F-016
measures what that changed when it stopped being a stricter reading.

A mutation applied outside the condition still returns a quiver, just not a
derived equivalent one -- research R-005 -- so callers that care about the class
must test admissibility first.
"""

import numpy as np

from . import invariants
from . import pathAlgebra
from . import plotting
from . import procedure
from . import reduction



def quiverMutationAtVertex(pathAlg, vertex):
    """Steps 1 to 7 of the procedure at `vertex`, without the cleanup after.

    The work is `procedure.mutateAtVertex`, which runs on linear combinations
    of paths; this is its face in the set-of-paths model the tables and the
    naming use.  The result carries its coefficients (`relCombinations`), so a
    chain of mutations does not lose them between steps.

    Does not check admissibility -- `mutationIsPossibleAtVertex` is that, and
    applying the rewrite without it returns a quiver that is not derived
    equivalent (research R-005).
    """
    return procedure.toPathAlgebra(*procedure.mutateAtVertex(
        pathAlg.quiver, procedure.relationsFrom(pathAlg), vertex))


def quiverMutationAtVertices(pathAlg, vertices : list, printMutationSteps = False):
    for i in range(len(vertices)):
        vertex = vertices[i]
        if vertex > 0:
            pathAlg = quiverMutationAtVertex(pathAlg, vertex)
        else:
            pathAlg = leftQuiverMutationAtVertex(pathAlg, -vertex)
        pathAlg = reduction.reducePathAlgebra(pathAlg)
        if printMutationSteps:
            print('Mutations: ', vertices[:i + 1])
            pathAlgebra.printPathAlgebra(pathAlg)
    return pathAlg


def leftQuiverMutationAtVertex(pathAlg, vertex):
    """Left mutation: the same procedure on the opposite algebra, read back."""
    return procedure.toPathAlgebra(*procedure.mutateLeftAtVertex(
        pathAlg.quiver, procedure.relationsFrom(pathAlg), vertex))


def mutationIsPossibleAtVertex(pathAlg, vertex, allowParallelArrows = True):
    """Whether the mutation procedure may be applied to pathAlg at vertex.

    The paper's criterion, in `procedure.isMutable`; this is its face for
    callers that speak `PathAlgebra`.  It used to be a stricter reading of the
    same theorem -- see F-016 for what the two differed by and what changing it
    changed.

    It rules mutation *out*, not in: the theorem's own hypothesis is on the
    algebra, and the paper says it is in general not equivalent to a condition
    on the quiver.  A rewrite performed on the strength of this can still fail
    to be a derived equivalence (research R-005), so a caller that cares about
    the class wants more than this alone.  It also refuses (False) when an
    oriented cycle lies upstream of `vertex`, which it cannot decide (round
    141; E-329, R-018; see `procedure.isMutable`).

    `allowParallelArrows = False` restores the refusal of any vertex of a quiver
    with parallel arrows anywhere, which is what the gate did while a path was a
    sequence of vertices.  It is for measuring what naming the arrows changed,
    not for producing answers.
    """
    return procedure.isMutable(pathAlg.quiver, procedure.relationsFrom(pathAlg), vertex,
                               allowParallelArrows = allowParallelArrows)


def isTiltingAtVertex(pathAlg, vertex):
    """Whether right mutation at `vertex` is a tilting mutation (J = 0).

    Ladkani 1001.4765, Prop. 2.3(c): it is exactly when, for every vertex
    i != vertex, the map p |-> (p beta)_beta, beta running over the arrows out
    of `vertex`, is injective on the paths i ~> vertex modulo the ideal.  The
    gate (`mutationIsPossibleAtVertex`) does not imply this: E-151 and E-318
    are admissible, key-kept steps with J != 0, and E-318's changes SNF(C + C^T),
    so it is not a derived equivalence.  Linear algebra over the rationals, on
    the arrow relations, so parallel arrows and coefficients are respected.

    **Refusals** (return False, as the gate refuses; round 141).  False means
    "not certified tilting": either J != 0, or one of two cases this code
    cannot decide, where it used to return True wrongly:

    - a relation with `arrowPaths.isIllegalRelation` True (not one source and
      one target, or a path revisiting a vertex): E-351's abd + cd on
      1->2->3->5, 4->3 returned True at 3 where Hom says not tilting;
    - an oriented cycle (or loop) with a path to `vertex`
      (`arrowPaths.hasCycleUpstream`): the paths into `vertex` are counted
      vertex-simple, so a non-simple one is missed (round 127: 1 <-> 2 with
      (1 2 1) = 0, 1 -> 3 -> 4 with (1 3 4) = 0, at 3, returned True; E-329's
      bag, a:4>5 b:5>4 g:5>1 x1:1>2 with ab, bagx1, at 1; R-018).

    A cycle elsewhere (not upstream) is not refused; there the function still
    warns (`CyclicQuiverWarning`) and is proved for acyclic quivers only
    (E-351).  The search calls this only on acyclic nodes, where neither
    refusal can come from a cycle.
    """
    from fractions import Fraction
    from . import arrowPaths as ap
    quiver = pathAlg.quiver
    ap.warnIfCyclic(quiver, "mutation.isTiltingAtVertex")
    relations = procedure.relationsFrom(pathAlg)
    if any(ap.isIllegalRelation(quiver, r) for r in relations):
        return False
    if ap.hasCycleUpstream(quiver, vertex):
        return False
    outArrows = ap.arrowsOutOf(quiver, vertex)
    for i in quiver.nodes:
        if i == vertex:
            continue
        candidates = ap.allPathsBetween(quiver, i, vertex)
        if not candidates:
            continue
        quotientDim = len(candidates) - len(ap.idealBasis(quiver, relations, i, vertex))
        if quotientDim == 0:
            continue
        rank, pivots = 0, {}
        for path in candidates:
            row = {}
            for beta in outArrows:
                reduced = ap.reduceAgainstPivots(ap.combination([path + (beta,)]),
                                                 ap.idealBasis(quiver, relations, i, beta[1]))
                for key, value in reduced.items():
                    row[(beta, key)] = Fraction(value)
            while row:
                head = min(row)
                if head not in pivots:
                    pivots[head] = {k: v / row[head] for k, v in row.items()}
                    rank += 1
                    break
                factor, pivot = row[head], pivots[head]
                row = {k: row.get(k, 0) - factor * pivot.get(k, 0) for k in set(row) | set(pivot)}
                row = {k: v for k, v in row.items() if v != 0}
        if rank < quotientDim:
            return False
    return True


def showMutationSteps(pathAlg, mutationVertexList, firstDisplayedStep = 0):
    """Mutate step by step, printing and plotting each one, for looking by hand.

    `quiverMutationAtVertices` is the same walk without the commentary.  This
    also flags a step where the Coxeter polynomial moves, which it must not do
    along an admissible path -- if it does, the sequence left the admissible
    region (research R-005).

    It was called `quiverMutation`, which now names the package.
    """
    baseCoxPol = invariants.coxeterPoly(pathAlg)
    print(invariants.coxeterPoly(pathAlg))
    pathAlgebra.printPathAlgebra(pathAlg)
    if firstDisplayedStep == 0:
        plotting.plotQuiver(pathAlg)
    for i in range(len(mutationVertexList)):
        if mutationVertexList[i] >= 0:
            pathAlg = quiverMutationAtVertex(pathAlg, mutationVertexList[i])
        else:
            pathAlg = leftQuiverMutationAtVertex(pathAlg, -mutationVertexList[i])
        pathAlg = reduction.reducePathAlgebra(pathAlg)
        currentCoxPol = invariants.coxeterPoly(pathAlg)
        cartMat = invariants.cartanMatrix(pathAlg)
        print(np.matrix(cartMat))
        if currentCoxPol != baseCoxPol:
            print('COXETER POLYNOMIAL HAS CHANGED!')
        print('Mutations: ', mutationVertexList[0:i + 1])
        print(currentCoxPol)
        pathAlgebra.printPathAlgebra(pathAlg)
        if i + 1 >= firstDisplayedStep:
            plotting.plotQuiver(pathAlg)
    return pathAlg


def reverseMutationSequence(mutationVertices, vertexNumbering):
    reverseMutationVertices = []
    for n in range(len(mutationVertices) - 1, -1, -1):
        reverseMutationVertices.append(-getVertexNumberingKeyFromValue(vertexNumbering, mutationVertices[n]))
    return reverseMutationVertices


def getVertexNumberingKeyFromValue(vertexNumbering, vertex):
    keyList = list(vertexNumbering.keys())
    valueList = list(vertexNumbering.values())
    if vertex > 0:
        position = valueList.index(vertex)
        key = keyList[position]
    else:
        position = valueList.index(-vertex)
        key = -keyList[position]
    return key
def leftQuiverMutationAtVertex(pathAlg, vertex):
    dualPathAlg = pathAlgebra.dualPathAlgebra(pathAlg)
    mutDualPathAlg = quiverMutationAtVertex(dualPathAlg, vertex)
    leftMutPathAlg = pathAlgebra.dualPathAlgebra(mutDualPathAlg)
    return leftMutPathAlg
