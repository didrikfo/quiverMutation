"""H-010 round 167.  b = c = 0 says: chi_{p,q} of the padded algebra depends on p + q only.
  maverick_lemma.py tree N       every tree on m <= N vertices, every pair u != v: is phi(G^{p,q}) a function of p + q?
                                 (test on (p,q) in {0,1}^2; Theorem 3 says: only the path with u, v its two ends)
  maverick_lemma.py graph N      the same for every connected graph on m <= N <= 7 vertices (trees are needed: which others pass?)
  maverick_lemma.py pair         exact b, c, a - a_A, d - d_A of an isolated pair with overlap m as a function of ALL
                                 (l1, l2, m, p, q): one symbolic 4 x 4 determinant
  maverick_lemma.py check L      the symbolic form against the determinant of the real Cartan matrix, l1, l2 <= L, all overlaps, pads <= 2
  maverick_lemma.py lna N        almost separate rows: chi_{p,q} of the Cartan matrix = that of the padded quipu of quipuForms, n <= N
"""
import sys, time, itertools
import networkx as nx, numpy as np, sympy as sp
sys.path.insert(0, "workshop/rounds/163"); sys.path.insert(0, ".")
import maverick_marked as mm
t0 = time.time()

# ---- trees ----
def phi(G, drop=()):
    H = G.subgraph([v for v in G if v not in drop]); n = len(H)
    if not n: return (1,)
    A = nx.to_numpy_array(H, dtype=int).astype(object); M = A * 0; c = [1]; I = A * 0      # Faddeev-LeVerrier, exact
    for i in range(n): I[i, i] = 1
    M = I.copy()
    for k in range(1, n + 1):
        AM = A.dot(M); ck = -sum(AM[i, i] for i in range(n)) // k; c.append(ck); M = AM + ck * I
    return tuple(c)
def sums_only(G, u, v):
    """phi(G^{p,q}) depends on p + q only  <=>  phi(G-u) = phi(G-v) and phi(G) + phi(G-u-v) = lam phi(G-u)."""
    a = phi(G, (u,))
    if a != phi(G, (v,)): return False
    g, b = phi(G), phi(G, (u, v)); b = (0, 0) + b; a = a + (0,)
    return all(x + y == z for x, y, z in zip(g, b, a))
def padtree(G, u, v, p, q):
    H = G.copy()
    for e, k, tag in ((u, p, "p"), (v, q, "q")):
        for i in range(k): H.add_edge(e, (tag, i)); e = (tag, i)
    return H

# ---- the pair, symbolically.  M0 = x U^T + U, U = all ones on and above the diagonal; M0 y = 1_J, J = (j0, j1], has the solution
# y_i = c x^(n-i) + [i <= j1] x^(j1-i) - [i <= j0] x^(j0-i), with c from the last row, x sum(y) + y_n = [n in J] ----
from sympy.polys.fields import field
from sympy import ZZ
K, x, P, A, F, D, R = field("x,P,A,F,D,R", ZZ)
def bilinear(X, n, I, J, x):
    """1_I^T M0^{-1} 1_J; X[k] = x^(position of break point k), positions increasing, X[n] = x^n; I, J pairs of break points."""
    geo = lambda lo, hi: (1 / X[lo] - 1 / X[hi]) / (x - 1)          # sum of x^(-i), lo < i <= hi
    part = lambda k, lo, hi: X[k] * geo(min(lo, k), min(hi, k))
    j0, j1 = J; last = 1 if j1 == n else 0
    c = (last - x * (part(j1, 0, n) - part(j0, 0, n)) - last) / (x * X[n] * geo(0, n) + 1)
    return c * X[n] * geo(*I) + part(j1, *I) - part(j0, *I)
def det(M):
    if len(M) == 1: return M[0][0]
    return sum((-1) ** j * M[0][j] * det([r[:j] + r[j + 1:] for r in M[1:]]) for j in range(len(M)))
def chisym(x, P, A, F, D, R):
    """det(xC^T + C) for relations (s1,t1), (s2,t2), s1 < s2 < t1 < t2 <= n; P = x^s1, A = x^(s2-s1), F = x^(t1-s2), D = x^(t2-t1),
    R = x^(n-t2).  Zeros of C above the diagonal: rows (0,s1] x columns (t1-1,n], rows (s1,s2] x columns (t2-1,n]."""
    X = [x / x, P, P * A, P * A * F / x, P * A * F * D / x, P * A * F * D * R]; n = 5
    e1, f1, e2, f2 = (0, 1), (3, 5), (1, 2), (4, 5)
    W, V, k = [e1, e2, f1, f2], [f1, f2, e1, e2], [1, 1, x, x]      # xC^T + C = M0 - sum k_i W_i V_i^T
    M = [[(1 if i == j else 0) - k[j] * bilinear(X, n, V[i], W[j], x) for j in range(4)] for i in range(4)]
    return (x * X[n] - 1) / (x - 1) * det(M)

if __name__ == "__main__":
    mode = sys.argv[1]
    if mode in ("tree", "graph"):
        for m in range(2, int(sys.argv[2]) + 1):
            Gs = nx.nonisomorphic_trees(m) if mode == "tree" else [G for G in nx.graph_atlas_g() if len(G) == m and nx.is_connected(G)]
            tot = near = hit = path = bad = form_bad = 0
            for G in Gs:
                ng = 0
                for u, v in itertools.combinations(G, 2):
                    tot += 1; near += phi(G, (u,)) == phi(G, (v,))
                    if sums_only(G, u, v):
                        hit += 1; isp = G.size() == m - 1 and max(dict(G.degree).values()) <= 2 and G.degree(u) == G.degree(v) == 1; path += isp; bad += not isp
                        if not isp and bad <= 3: print("   not a path:", sorted(G.edges), u, v)
                    if m <= 6:        # the criterion itself, against padded graphs with p + q <= 3
                        d = all(len({phi(padtree(G, u, v, p, s - p)) for p in range(s + 1)}) == 1 for s in (1, 2, 3))
                        form_bad += d != sums_only(G, u, v)
            print(mode, "m", m, "pairs", tot, "| phi(G-u) = phi(G-v):", near, "| depends on p+q only:", hit, "| of these path+ends:", path,
                  "| exceptions", bad, "| criterion wrong", form_bad if m <= 6 else "-", round(time.time() - t0, 1), flush=True)
    elif mode in ("pair", "check"):
        if mode == "pair":
            c = chisym(x, P, A, F, D, R); N = P * A * F * D * R; diff = c - (x * N - 1) / (x - 1)
            num, den = diff.numer.as_expr(), diff.denom.as_expr(); print("chi - chi_A =", sp.factor(num / den), round(time.time() - t0, 1))
            po = sp.Poly(num, P.as_expr(), R.as_expr())
            for mon, co in po.terms(): print("  coefficient of P^%d R^%d in the numerator:" % mon, sp.factor(co))
            q = sp.Poly(c.numer.as_expr(), P.as_expr(), R.as_expr()); e = lambda i, j: q.coeff_monomial(P.as_expr() ** i * R.as_expr() ** j)
            print("ad - bc =", sp.factor((e(1, 1) * e(0, 0) - e(1, 0) * e(0, 1)) / c.denom.as_expr() ** 2), "* (P R)")
            for m in (1, 2, 3, 4): print("  overlap m =", m, ": chi - chi_A =", sp.factor((num / den).subs(F.as_expr(), x.as_expr() ** m)))
        else:
            from fractions import Fraction
            bad = tot = 0; X = 3
            def exact(r, n):
                C = sp.zeros(n, n); last = n
                for i in range(n, 0, -1):
                    if i <= len(r) and r[i - 1]: last = min(last, i + r[i - 1] - 1)
                    for j in range(i, last + 1): C[i - 1, j - 1] = 1
                return (X * C.T + C).det(method="bareiss")
            L = int(sys.argv[2])
            for l1 in range(2, L + 1):
                for l2 in range(2, L + 1):
                    for g in range(1, l1):
                        if g + l2 <= l1: continue
                        for s1, r in itertools.product((1, 2, 3), (0, 1, 2)):
                            n = s1 + g + l2 + r; row = [0] * n; row[s1 - 1] = l1; row[s1 + g - 1] = l2; tot += 1
                            Y = Fraction(X); bad += chisym(Y, Y ** s1, Y ** g, Y ** (l1 - g), Y ** (g + l2 - l1), Y ** r) != int(exact(row, n))
            print("symbolic chi against the real determinant at x = 3:", tot, "padded pairs, failures", bad, round(time.time() - t0, 1))
    elif mode == "lna":
        from quivermutation import quipuForms as qf
        for n in range(4, int(sys.argv[2]) + 1):
            bad = tot = 0
            for r in mm.rows(n, 1, 2):
                r = [int(v) for v in r[:-1]]
                for p, q in mm.PADS:
                    k = [0] * p + r + [0] * q; g = qf.quipuForAlmostSeparateLNA(len(k) + 2, k)
                    T = g[0] if isinstance(g, tuple) and not isinstance(g[0], tuple) else g
                    if isinstance(T, tuple): T = qf.graphFromQuipuParameters(*T)
                    T = nx.convert_node_labels_to_integers(nx.Graph(T)); co = nx.bipartite.color(T); X = mm.XS[0]; P = mm.P; N = len(T)
                    # chi(x) = det(x E^T + E), E = Euler matrix of the bipartite orientation: E = I - (edges black -> white)
                    E_ = sp.zeros(N, N)
                    for i in range(N): E_[i, i] = 1
                    for u, v in T.edges:
                        u, v = (u, v) if co[u] else (v, u); E_[u, v] = -1
                    tot += 1; val = int((3 * E_.T + E_).det(method="bareiss"))
                    bad += (val - int(mm.dets(np.array([r + [0]]), p, q, 3)[0])) % P != 0
            print("lna n", n, "checks", tot, "failures", bad, round(time.time() - t0, 1), flush=True)
