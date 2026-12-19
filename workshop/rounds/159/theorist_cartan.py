# r159 theorist: zero pattern of the Cartan matrix of the repo's A_n = LNA(n, (n-1, 0, ...)). Usage: theorist_cartan.py n
import sys; sys.path.insert(0, '.')
G = {'__name__': 'tt'}
exec(open('workshop/rounds/107/toolsmith_tiltsearch.py').read().split("print('== algebra check on hits")[0], G)
from quivermutation import invariants
n = int(sys.argv[1]); C = invariants.cartanMatrix(G['An'](n), exact=True).tolist()
z = sorted((i + 1, j + 1) for i in range(n) for j in range(n) if C[i][j] == 0)
up = sorted((i, j) for i in range(1, n + 1) for j in range(i + 1, n + 1))
lo = [p for p in z if p[0] > p[1]]
print('n', n, 'zeros', len(z), '= n(n-1)/2+1:', len(z) == n*(n-1)//2 + 1, '| strict upper all zero:', set(up) <= set(z),
      '| zeros below diagonal:', lo, '| diagonal nonzero:', all(C[i][i] for i in range(n)))
