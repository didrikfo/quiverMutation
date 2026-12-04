"""Round 145 theorist: independent K0 check of N_17(6) (linear A_17, rad^6 = 0), sympy only.
Phi = -C C^{-T}, C_{ij} = dim e_i A e_j (1 iff i <= j < i + 6); uniserial [a-b] has class sum_{a<=i<=b} e_i
(either side of Phi, both conventions tried). Prints chi factored and the multiset of +- K0 periods.
Usage: .venv/bin/python workshop/rounds/145/theorist_k0.py"""
import sympy as sp
from collections import Counter
n, r = 17, 6
C = sp.Matrix(n, n, lambda i, j: 1 if i <= j < i + r else 0)
x = sp.symbols('x')
for name, Phi in (('-C C^-T', -C * C.inv().T), ('-C^T C^-1', -C.T * C.inv())):
    print(name, sp.factor_list(Phi.charpoly(x).as_expr()))
    cnt = Counter()
    for a in range(n):
        for b in range(a, min(n, a + r)):
            v = sp.Matrix([1 if a <= i <= b else 0 for i in range(n)])
            w, p0 = v, None
            for p in range(1, 200):
                w = Phi * w
                if w == v: p0 = (p, '+'); break
                if w == -v: p0 = (p, '-'); break
            cnt[p0] += 1
    print('  p0 counts', sorted(cnt.items(), key=str), 'total', sum(cnt.values()))
