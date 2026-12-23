"""Round 161 scholar, response: spectral radius of the Coxeter matrix Phi and "is char poly a product of cyclotomics" at the LNAs
of the growth table; also the Phi-order (least a <= 2000 with Phi^a = +-I).  usage (repo root): .venv/bin/python workshop/rounds/161/scholar_k0.py"""
import sympy as sp, numpy as np
def cartan(rel):
    r = [int(c) for c in rel]; n = len(r) + 2
    U = [min([n] + [j + r[j - 1] - 1 for j in range(i, n + 1) if j - 1 < len(r) and r[j - 1] > 0]) for i in range(1, n + 1)]
    return sp.Matrix(n, n, lambda i, j: 1 if i <= j < U[i] else 0)
x = sp.symbols("x")
for rel in ["3333333333330", "8888888000000", "444444444400", "555555555000", "666666660000", "777777700000", "66666666666000",
            "777777777000000", "0033440400", "00334403330", "0044055000", "88888888000000", "30302", "90000000", "34504030"]:
    C = cartan(rel); n = C.shape[0]; Phi = -C.inv().T * C; p = Phi.charpoly(x)
    fac = sp.factor_list(p.as_expr())[1]
    cyc = all(sp.Poly(f, x).is_cyclotomic for f, _ in fac)
    rad = max(abs(np.roots([float(c) for c in p.all_coeffs()])))
    P = np.array(Phi.tolist(), dtype=object); I = np.array(sp.eye(n).tolist(), dtype=object); Q, o = P, None
    if cyc:
        for a in range(1, 2001):
            if (Q == I).all() or (Q == -I).all(): o = a; break
            Q = Q.dot(P)
    print("%-16s n=%d cyclotomic product: %s  radius %.4f  order up to sign: %s" % (rel, n, cyc, rad, o))
