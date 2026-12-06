"""SNF(C + C^T) of the nodes the cross detector skips (canonicalKey None) in one ball. (Referee's nokey.py, round 147.)"""
import sys, copy
sys.path.insert(0, '.'); sys.path.insert(0, 'workshop/rounds/147')
import toolsmith_t10d12 as t, experimentalist_h032 as e
from quivermutation import search, pathAlgebra, fingerprint, invariants
from quivermutation import nakayama as nk
name, side, D, flag = sys.argv[1], sys.argv[2], int(sys.argv[3]), sys.argv[4]
L = nk.LinearNakayamaAlgebra.fromClassName(name); s0 = e.snfOf(L); k0 = invariants.coxeterKey(L)
s = pathAlgebra.dualPathAlgebra(L) if side == 'dual' else L
out = []
def visit(A, path):
    B = pathAlgebra.dualPathAlgebra(A) if side == 'dual' else A
    if fingerprint.canonicalKey(B) is None:
        out.append((len(path), e.snfOf(A)[-3:], e.snfOf(A) == s0, invariants.coxeterKey(A) == k0,
                    A.quiver.number_of_edges()))
search.mutationSearchDepthFirst(copy.deepcopy(s), D, printOutput=False, visitor=visit, visited=fingerprint.Visited(),
                                refuseNonTilting=(flag == 'on'))
print(name, side, D, flag, 'noKey visits', len(out), 'distinct', sorted(set(out)))
