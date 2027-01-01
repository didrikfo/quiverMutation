"""Round 170 experimentalist: print the certificate lattices behind experimentalist_exactlat.py `pieces` for the 140 pair
and the 7 pairs: for each separating L_g the reduced Gram matrix of C on a and on b, det, and the smallest values of
C(x,x) with multiplicity; for the hyperbolic piece K = ker salem(Phi), SNF of S|K, C|K and whether the value histogram of
the discriminant form of S|K agrees.   usage: timeout 10m .venv/bin/python -W ignore workshop/rounds/170/experimentalist_grams.py
"""
import collections
import sympy as sp
from sympy.matrices.normalforms import smith_normal_form
import experimentalist_exactlat as E

def snf(M):
    D = smith_normal_form(sp.Matrix(M), domain=sp.ZZ); return sorted(abs(int(D[i, i])) for i in range(D.shape[0]) if abs(int(D[i, i])) != 1)
ints = lambda G: [[int(v) for v in r] for r in G]
for N, size, a, b, a2, A, B, A2, cls in E.rows():
    if cls == "KNOWN-NO": continue
    print(f"{cls} N={N} size={size} a={E.dig(a)} b={E.dig(b)}")
    fl = sp.factor_list(sp.Matrix(A.Phi).charpoly(E.X).as_expr(), E.X)[1]; print("  charpoly", fl)
    for g, d, l, p in E.pieces(A, B):
        G = []
        for Y in (A, B):
            r = E.reduce_(E.satker(E.polyval(sp.sympify(g, {"x": E.X}), sp.Matrix(Y.Phi))), sp.Matrix(Y.S)); G.append(E.gram(r, sp.Matrix(Y.C)))
        print(f"  L[{g}] rank {d} isometric={l}")
        for nm, M in zip("ab", G):
            r = len(M); S = [[M[i][j] + M[j][i] for j in range(r)] for i in range(r)]; top = max(S[i][i] for i in range(r))
            h = collections.Counter(int(sum(v[i] * M[i][j] * v[j] for i in range(r) for j in range(r))) for v in E.short(S, top))
            print(f"    {nm}: C|L={ints(M)} det={sp.Matrix(ints(M)).det()} SNF(S|L)={snf(ints(S))} values<= {top / 2}: {sorted(h.items())}")
    f = [f for f, m in fl if not sp.Poly(f, E.X).is_cyclotomic][0]; info = []
    for Y in (A, B):
        r = sp.Matrix(E.satker(E.polyval(f, sp.Matrix(Y.Phi)))); SK, CK = r * sp.Matrix(Y.S) * r.T, r * sp.Matrix(Y.C) * r.T
        info.append((snf(SK), snf(CK), E.Z.qS(E.Z.imat(SK.tolist()))))
    print(f"  K[salem] SNF(S|K) {info[0][0]} / {info[1][0]}  SNF(C|K) {info[0][1]} / {info[1][1]}  q(S|K) equal={info[0][2] == info[1][2]}")
