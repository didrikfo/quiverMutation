"""Round 170 experimentalist: F-055's Cartan-lattice test (is there R in GL_n(Z) with R^T C_a R = C_b ?) with no floats
in any verdict, on E-292's 20 pairs (the group-of-140 pair, the 7 pairs carried by q_S in E-398, and the 12 pairs whose
Phi are not GL_n(Z)-conjugate = independent truth NO), each with its within-quipu control (truth YES).

Mode `exact`: E-398's column search (rounds/158/experimentalist_zcong.py, whose Cartan builder, integer moments and pair
rule are imported), with its weakest step replaced.  lam is enclosed by an exact sign change, the eigenvectors p, q
are evaluated in mpmath interval arithmetic (400 bits), the majorant form M is replaced by a rational Mh with
|M - Mh| <= 2^-60 entrywise, and the vectors with Mh(x) <= bound_hi + EPS are enumerated by Fincke-Pohst in Fractions.
EPS covers the rounding: M >= (c - n 2^-60) I is checked by an exact LDL of Mh - c I.  Candidates, cross moments and R
are exact integers.   `exact shrink` plants an error (bound times 1/2): the YES controls should then fail.

Mode `pieces`: a second, independent route.  For each product g of primary cyclotomic parts of charpoly(Phi), R maps
L_g = ker g(Phi) onto L_g and P_g = (projection of Z^n to ker g(Phi) (x) Q) onto P_g, preserving the bilinear form C.
These lattices are positive definite; isometry is decided by exact enumeration.  One non-isometric piece = NO.

usage (repo root):  timeout 10m .venv/bin/python -W ignore workshop/rounds/170/experimentalist_exactlat.py exact|pieces|shrink
"""
import sys, os, time, math, itertools
from fractions import Fraction as F
import numpy as np
import sympy as sp
from mpmath import iv
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "158"))
sys.path.insert(0, os.getcwd())
import experimentalist_zcong as Z
iv.prec = 400
X = sp.Symbol("x")

def dig(t): return "".join(map(str, t))
def q2iv(f): return iv.mpf(f.numerator) / iv.mpf(f.denominator)
def up(v):                                     # rational upper / lower end of an interval
    return mp2F(v.b)
def lo(v): return mp2F(v.a)
def mp2F(e):
    s, m, x, _ = e._mpi_[0] if hasattr(e, "_mpi_") else e._mpf_
    r = F(int(m)) * (F(2) ** int(x)); return -r if s else r

# ------------------------------------------------------------------ rational positive definite enumeration
def ldl(M):
    n = len(M); A = [list(map(F, r)) for r in M]; Q = [[F(0)] * n for _ in range(n)]
    for i in range(n):
        if A[i][i] <= 0: return None
        Q[i][i] = A[i][i]
        for j in range(i + 1, n): Q[i][j] = A[i][j] / A[i][i]
        for j in range(i + 1, n):
            for k in range(i + 1, n): A[j][k] -= Q[i][j] * A[i][k]
    return Q

def short(M, bound):
    """every x in Z^n with x^T M x <= bound; M rational positive definite; exact."""
    Q = ldl(M); assert Q is not None; n = len(M); out = []; x = [0] * n
    def rec(i, rem):
        c = -sum((Q[i][j] * x[j] for j in range(i + 1, n)), F(0))
        t = rem / Q[i][i]; r = F(math.isqrt((t.numerator << 40) // t.denominator) + 1, 1 << 20)   # r >= sqrt(t)
        for v in range(math.ceil(c - r), math.floor(c + r) + 1):
            u = rem - Q[i][i] * (v - c) ** 2
            if u < 0: continue
            x[i] = v
            if i == 0: out.append(tuple(x))
            else: rec(i - 1, u)
        x[i] = 0
    rec(n - 1, F(bound)); return out

# ------------------------------------------------------------------ mode exact
def enclose(A):
    """charpoly, rational enclosure of the largest root lam, and p, q as interval vectors with S(p, q) = 1."""
    n = A.n; ch = sp.Poly(sp.Matrix(A.Phi).charpoly(X).as_expr(), X); co = [int(c) for c in ch.all_coeffs()]
    assert co == co[::-1] or co == [-c for c in co[::-1]]                       # 1/lam is a root too
    ev = lambda t: sum((c * t ** (n - i) for i, c in enumerate(co)), F(0))
    facs = [(f, m) for f, m in sp.factor_list(ch.as_expr(), X)[1]]
    salem = [(sp.Poly(f, X), m) for f, m in facs if not sp.Poly(f, X).is_cyclotomic]
    assert len(salem) == 1 and salem[0][1] == 1                                 # so lam is a simple eigenvalue
    a = F(A.lam).limit_denominator(10 ** 9) - F(1, 10 ** 6); b = a + F(2, 10 ** 6)
    assert ev(a) * ev(b) < 0 and a > 1
    while b - a > F(1, 1 << 380):
        m = (a + b) / 2
        m = F(round(m * (1 << 384)), 1 << 384)
        if ev(a) * ev(m) <= 0: b = m
        else: a = m
    lam = iv.mpf([q2iv(a).a, q2iv(b).b])
    def eig(mu):                               # h(Phi) v with h = charpoly / (x - mu): in ker(Phi - mu)
        h = [iv.mpf(co[0])]
        for c in co[1:-1]: h.append(h[-1] * mu + c)
        for g in range(n):
            v = [sum((h[n - 1 - k] * int(A.pow[k][i, g]) for k in range(n)), iv.mpf(0)) for i in range(n)]
            if any(0 not in t for t in v): return v
    p, q = eig(lam), eig(1 / lam)
    Sm = lambda u, v: sum((u[i] * A.S[i][j] * v[j] for i in range(n) for j in range(n) if A.S[i][j]), iv.mpf(0))
    np_ = iv.mpf(max(abs(float(t.mid)) for t in p)); p = [t / np_ for t in p]
    pq = Sm(p, q); assert 0 not in pq; q = [t / pq for t in q]
    c = iv.mpf(math.sqrt(max(abs(float(t.mid)) for t in q) / max(abs(float(t.mid)) for t in p)))
    return lam, [t * c for t in p], [t / c for t in q]

def exact(A, B, shrink=F(1)):
    n = A.n; lam, pa, qa = enclose(A); lamb, pb, qb = enclose(B)
    assert Z.signature(A.S) == Z.signature(B.S) == (n - 1, 1)
    assert sp.Matrix(A.Phi).charpoly() == sp.Matrix(B.Phi).charpoly()
    d = [sum((A.S[i][j] * (qa[j] - pa[j]) for j in range(n)), iv.mpf(0)) for i in range(n)]
    Mh = [[None] * n for _ in range(n)]
    for i in range(n):
        for j in range(n):
            m = A.S[i][j] + d[i] * d[j]; h = F(round((lo(m) + up(m)) / 2 * (1 << 62)), 1 << 62)
            assert max(up(m) - h, h - lo(m)) <= F(1, 1 << 60); Mh[i][j] = h
    c = F(1)
    while ldl([[Mh[i][j] - (c if i == j else 0) for j in range(n)] for i in range(n)]) is None: c /= 2
    al = [sum((B.S[g][j] * qb[j] for j in range(n)), iv.mpf(0)) for g in range(n)]
    be = [sum((B.S[g][j] * pb[j] for j in range(n)), iv.mpf(0)) for g in range(n)]
    sig = iv.mpf(F(math.sqrt(sum(float(t.mid) ** 2 for t in be) / sum(float(t.mid) ** 2 for t in al)) / float(lam.mid)).limit_denominator(1000).numerator) \
        / F(math.sqrt(sum(float(t.mid) ** 2 for t in be) / sum(float(t.mid) ** 2 for t in al)) / float(lam.mid)).limit_denominator(1000).denominator
    def bnd(g):
        f = lambda s2: B.S[g][g] - 2 * al[g] * be[g] + s2 * al[g] * al[g] + be[g] * be[g] / s2
        return max(up(f(sig)), up(f(sig * lam * lam)))                          # convex in s2: max at an end
    bs = [bnd(g) for g in range(n)]; EPS = F(1, 1 << 20)
    assert F(n, 1 << 60) * max(bs) / (c - F(n, 1 << 60)) < EPS                  # |x^T (M - Mh) x| <= n 2^-60 |x|^2
    gens = []
    for g in sorted(range(n), key=lambda g: bs[g]):
        if Z.krylov_rank(B, gens + [g]) > (Z.krylov_rank(B, gens) if gens else 0): gens.append(g)
        if Z.krylov_rank(B, gens) == n: break
    e = lambda g: [int(i == g) for i in range(n)]
    nvec, cand = 0, {}
    for g in gens:
        vs = short(Mh, (bs[g] + EPS) * shrink); nvec += len(vs)
        tg = [B.mom(e(g), e(g), k) for k in range(n)]
        cand[g] = [v for v in vs if all(A.mom(v, v, k) == tg[k] for k in range(n))]
    cols, idx = [], []
    for g in gens:
        for k in range(n):
            col = list(B.pow[k][:, g])
            if len(cols) < n and sp.Matrix(cols + [col]).rank() > len(cols): cols.append(col); idx.append((g, k))
    Kbi = sp.Matrix(cols).T.inv(); CA, CB = sp.Matrix(A.C), sp.Matrix(B.C); sol = []
    def rec(i, xs):
        if sol: return
        if i == len(gens):
            X_ = dict(zip(gens, xs))
            R = sp.Matrix([list(A.pow[k].dot(np.array(X_[g], dtype=object))) for g, k in idx]).T * Kbi
            if all(v.q == 1 for v in R) and R.T * CA * R == CB: sol.append(R)
            return
        for v in cand[gens[i]]:
            if all(A.mom(u, v, k) == B.mom(e(h), e(gens[i]), k) for u, h in zip(xs, gens) for k in range(1 - n, n)): rec(i + 1, xs + [v])
    rec(0, [])
    return {"yes": bool(sol), "nvec": nvec, "cand": [len(cand[g]) for g in gens], "det": abs(int(sol[0].det())) if sol else None}

# ------------------------------------------------------------------ mode pieces
def satker(M):
    """Z-basis (rows) of the saturated kernel {x in Z^n : M x = 0}."""
    from sympy.matrices.normalforms import smith_normal_decomp
    D, U, V = smith_normal_decomp(sp.Matrix(M), domain=sp.ZZ); r = sp.Matrix(M).rank()
    assert U * sp.Matrix(M) * V == D
    return [list(map(int, V[:, j])) for j in range(r, V.shape[1])]

def polyval(f, Phi):
    M = sp.zeros(Phi.shape[0])
    for c in sp.Poly(f, X).all_coeffs(): M = M * Phi + c * sp.eye(Phi.shape[0])
    return M

def zbasis(rows):
    """Z-basis of the lattice spanned by rational rows."""
    from sympy.matrices.normalforms import hermite_normal_form
    d = 1
    for r in rows:
        for v in r: d = math.lcm(d, int(sp.Rational(v).q))
    M = sp.Matrix([[int(v * d) for v in r] for r in rows]); rk = M.rank()
    from sympy.polys.matrices import DomainMatrix
    H = hermite_normal_form(M.T, D=None).T
    H = [list(H[i, :]) for i in range(H.shape[0]) if any(H[i, :])]
    assert len(H) == rk
    return [[sp.Rational(v, d) for v in r] for r in H]

def reduce_(rows, S):
    """greedy pairwise reduction for the positive definite form S (keeps the lattice)."""
    rows = [sp.Matrix(r) for r in rows]; ip = lambda u, v: (u.T * S * v)[0]; ch = True
    while ch:
        ch = False
        for i in range(len(rows)):
            for j in range(len(rows)):
                if i == j: continue
                m = round(ip(rows[i], rows[j]) / ip(rows[j], rows[j]))
                if m:
                    w = rows[i] - m * rows[j]
                    if ip(w, w) < ip(rows[i], rows[i]): rows[i] = w; ch = True
    return [list(r) for r in rows]

def gram(rows, C):
    R = sp.Matrix(rows); G = R * C * R.T; return [[F(int(v.p), int(v.q)) for v in G.row(i)] for i in range(len(rows))]

def isometric(Ga, Gb):
    """is there U in GL_r(Z), U^T Ga U = Gb, Ga, Gb non-symmetric with positive definite symmetrisation; exact."""
    r = len(Ga); Sa = [[Ga[i][j] + Ga[j][i] for j in range(r)] for i in range(r)]
    if sp.Matrix(r, r, lambda i, j: sp.Rational(Ga[i][j].numerator, Ga[i][j].denominator)).det() != \
       sp.Matrix(r, r, lambda i, j: sp.Rational(Gb[i][j].numerator, Gb[i][j].denominator)).det(): return False, "det"
    vs = short(Sa, max(2 * Gb[i][i] for i in range(r)))
    f = lambda u, v: sum(u[i] * Ga[i][j] * v[j] for i in range(r) for j in range(r) if u[i] and v[j])
    byn = {}
    for v in vs: byn.setdefault(f(v, v), []).append(v)
    def rec(xs):
        i = len(xs)
        if i == r: return True
        return any(rec(xs + [v]) for v in byn.get(Gb[i][i], []) if all(f(u, v) == Gb[j][i] and f(v, u) == Gb[i][j] for j, u in enumerate(xs)))
    return rec([]), "enum"

def pieces(A, B):
    ch = sp.Matrix(A.Phi).charpoly(X).as_expr(); fl = sp.factor_list(ch, X)[1]; out = []
    cyc = [(f, m) for f, m in fl if sp.Poly(f, X).is_cyclotomic]
    for k in range(1, len(cyc) + 1):
        for sub in itertools.combinations(cyc, k):
            g = sp.prod([f ** m for f, m in sub]); co = sp.quo(ch, g, X)
            s, t, one = sp.gcdex(g, co, X); assert one == 1                     # t * co = projector onto ker g
            res = {}
            for kind in "LP":
                Gs = []
                for Y in (A, B):
                    Ph = sp.Matrix(Y.Phi); S = sp.Matrix(Y.S)
                    rows = satker(polyval(g, Ph)) if kind == "L" else zbasis(polyval(sp.rem(t * co, ch, X), Ph).T.tolist())
                    Gs.append(gram(reduce_(rows, S), sp.Matrix(Y.C)))
                    assert ldl([[Gs[-1][i][j] + Gs[-1][j][i] for j in range(len(rows))] for i in range(len(rows))]) is not None
                res[kind] = isometric(*Gs)
            out.append((str(sp.factor(g)), sp.degree(g, X), res["L"], res["P"]))
    return out

def rows():
    for N in (9, 10, 11, 12):
        for size, a, b, a2 in Z.pairs(N):
            A, B = Z.Alg(Z.cartan(N, a)), Z.Alg(Z.cartan(N, b))
            if Z.signature(A.S) != (N - 1, 1) or Z.signature(B.S) != (N - 1, 1): continue
            if sp.Matrix(A.Phi).charpoly() != sp.Matrix(B.Phi).charpoly(): continue
            qd = Z.qS(A.S) != Z.qS(B.S); zd = Z.zphi(A.Phi) != Z.zphi(B.Phi)
            cls = "140" if not qd else ("KNOWN-NO" if zd else "SEVEN")
            yield N, size, a, b, a2, A, B, Z.Alg(Z.cartan(N, a2)), cls

if __name__ == "__main__":
    mode = sys.argv[1]; tally = {}
    for N, size, a, b, a2, A, B, A2, cls in rows():
        t = time.time(); head = f"{cls:8s} N={N} size={size} a={dig(a)} b={dig(b)} a2={dig(a2)}"
        if mode in ("exact", "shrink"):
            k = F(1, 2) if mode == "shrink" else F(1)
            r, rc = exact(A, B, k), exact(A, A2, k); vx, vc = r["yes"], rc["yes"]
            print(f"{head} CROSS {r} | CTRL {rc} {time.time() - t:.1f}s", flush=True)
        else:
            pr, pc = pieces(A, B), pieces(A, A2)
            bad = [(g, d, k) for g, d, l, p in pr for k, v in (("L", l), ("P", p)) if not v[0]]
            badc = [(g, d, k) for g, d, l, p in pc for k, v in (("L", l), ("P", p)) if not v[0]]
            vx, vc = not bad, not badc
            print(f"{head} pieces={2 * len(pr)} CROSS nonisometric={bad} | CTRL nonisometric={badc} {time.time() - t:.1f}s", flush=True)
        for w, v in ((cls, vx), ("CTRL", vc)): tally[(w, v)] = tally.get((w, v), 0) + 1
    print("SUMMARY (class, congruent / all pieces isometric): count", tally)
