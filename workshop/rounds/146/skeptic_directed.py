# Directedness check: End(T_X)=k, no two-way Hom, no X->Y->X products on the 16 E-368 rows (adapted from referee).
import sys, itertools
sys.path.insert(0, 'workshop/rounds/145'); sys.path.insert(0, 'workshop/rounds/146')
import toolsmith_ownendt as T
from toolsmith_ownendt import E, R143, OwnEndT
import skeptic_twist as ST
for w in ('b', 'a'):
    for d, mv, A, k, ch in R143.steps(w):
        with T.nolib(): Eo = OwnEndT(A, k).table().rad()
        n = len(Eo.T)
        rep = [(X, Y) for X, Y in itertools.permutations(range(n), 2) if ST.nz(Eo.M[(X, Y, X)])]
        both = sum(1 for X, Y in itertools.combinations(range(n), 2) if Eo.basis[(X, Y)] and Eo.basis[(Y, X)])
        diag = max(len(Eo.basis[(X, X)]) for X in range(n))
        print(w, d, mv, 'n', n, 'nonzero XYX', len(rep), 'pairs with Hom both ways', both, 'max dim End(T_X)', diag, flush=True)
