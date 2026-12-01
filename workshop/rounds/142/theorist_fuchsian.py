"""Round 142 theorist: H-033 pre-registration support.

(1) For a weight triple (p1, p2, p3), build the Z-graded Fuchsian ring R = (+)_{n>=0} S_{n w}, S = k[x1,x2,x3]/(x1^p1 +
    x2^p2 + x3^p3) graded by L(p1,p2,p3), w = c - x1 - x2 - x3 (Lenzing-de la Pena). Compute minimal algebra generators
    and minimal relation degrees of R by linear algebra mod a large prime up to degree NMAX (own code, no library).
(2) Coxeter polynomial of LNAs given by digit strings (own Cartan code), cyclotomic factorisation, order of Phi.
Usage (repo root): timeout 10m .venv/bin/python workshop/rounds/142/theorist_fuchsian.py [NMAX]
"""
import sys, itertools
from math import lcm
import sympy as sp

P = 2**31 - 1


def rank_mod(rows):
    rows = [dict(r) for r in rows if r]
    piv = {}
    rk = 0
    for r in rows:
        r = {k: v % P for k, v in r.items() if v % P}
        while r:
            k = min(r)
            if k in piv:
                pr = piv[k]; f = r[k]
                for kk, vv in pr.items():
                    r[kk] = (r.get(kk, 0) - f * vv) % P
                    if r[kk] == 0: del r[kk]
            else:
                inv = pow(r[k], P - 2, P)
                piv[k] = {kk: vv * inv % P for kk, vv in r.items()}
                rk += 1
                break
    return rk


class Fuchsian:
    def __init__(s, p):
        s.p = p  # p[0] == 2 assumed only for reduction x1^p1 -> -(x2^p2 + x3^p3); general p1 works too

    def normal(s, mono):
        # L-degree normal form of x^mono: (l1,l2,l3, l) with 0 <= li < pi
        return tuple(m % q for m, q in zip(mono, s.p)) + (sum(m // q for m, q in zip(mono, s.p)),)

    def wdeg(s, n):
        r = [(-n) % q for q in s.p]
        qs = [(-n - ri) // q for ri, q in zip(r, s.p)]
        return tuple(r) + (n + sum(qs),)

    def basis(s, n):
        # monomials x1^e1 x2^e2 x3^e3 with e1 < p1 (S is free over k[x2,x3] on 1..x1^(p1-1)) of degree n w
        t = s.wdeg(n)
        if t[3] < 0: return []
        out = []
        l = t[3]
        for e1 in range(s.p[0]):
            if e1 % s.p[0] != t[0]: continue
            for j in range(l + 1):  # distribute the c's between x2 and x3 (x1 part fixed: e1 < p1)
                e2 = t[1] + s.p[1] * j
                e3 = t[2] + s.p[2] * (l - j)
                out.append((e1, e2, e3))
        return out

    def mul(s, a, b):
        # a, b: dict mono -> coeff, reduce x1^p1 = -(x2^p2 + x3^p3)
        out = {}
        stack = [((m1[0] + m2[0], m1[1] + m2[1], m1[2] + m2[2]), c1 * c2) for m1, c1 in a.items() for m2, c2 in b.items()]
        while stack:
            m, c = stack.pop()
            if m[0] >= s.p[0]:
                stack.append(((m[0] - s.p[0], m[1] + s.p[1], m[2]), -c))
                stack.append(((m[0] - s.p[0], m[1], m[2] + s.p[2]), -c))
            else:
                out[m] = (out.get(m, 0) + c) % P
        return {m: c for m, c in out.items() if c}

    def presentation(s, NMAX):
        B = {n: s.basis(n) for n in range(NMAX + 1)}
        assert B[0] == [(0, 0, 0)]
        gens = []  # (deg, poly)
        prods = {}  # n -> list of polys spanning (R_+^2)_n
        for n in range(1, NMAX + 1):
            idx = {m: i for i, m in enumerate(B[n])}
            span = []
            for (g, f) in gens:
                for mono in B[n - g]:
                    span.append(s.mul(f, {mono: 1}))
            vec = lambda f: {idx[m]: c for m, c in f.items()}
            rk = rank_mod([vec(f) for f in span])
            need = len(B[n]) - rk
            if need:
                cur = [vec(f) for f in span]
                for mono in B[n]:
                    if rank_mod(cur + [{idx[mono]: 1}]) > rank_mod(cur):
                        cur.append({idx[mono]: 1}); gens.append((n, {mono: 1}))
                        if len(cur) and rank_mod(cur) == len(B[n]): break
        # relations: kernel K of k[y] -> R; minimal relations in degree n = dim K_n - dim (sum_j y_j K_{n-g_j})
        gdeg = [g for g, _ in gens]
        K = {}      # n -> list of kernel vectors, as dicts exponent-tuple -> coeff
        D = []
        for n in range(1, NMAX + 1):
            idx = {m: i for i, m in enumerate(B[n])}
            monos = [e for e in itertools.product(*[range(n // g + 1) for g in gdeg]) if sum(a * g for a, g in zip(e, gdeg)) == n]
            cols = []
            for e in monos:
                f = {(0, 0, 0): 1}
                for a, (g, h) in zip(e, gens):
                    for _ in range(a): f = s.mul(f, h)
                cols.append({idx[m]: c for m, c in f.items()})
            ker = nullspace_mod(cols, len(B[n]))
            K[n] = [{monos[i]: c for i, c in v.items()} for v in ker]
            lower = []
            for j, g in enumerate(gdeg):
                for v in K.get(n - g, []):
                    lower.append({tuple(a + (1 if jj == j else 0) for jj, a in enumerate(e)): c for e, c in v.items()})
            mi = {e: i for i, e in enumerate(monos)}
            rl = rank_mod([{mi[e]: c for e, c in v.items()} for v in lower])
            D += [n] * (len(K[n]) - rl)
        return gdeg, D


def nullspace_mod(cols, nrows):
    """columns: list of dicts row -> coeff; return basis of {x : sum x_i col_i = 0} mod P as dicts i -> coeff"""
    m = len(cols)
    import numpy as np
    A = [[0] * m for _ in range(nrows)]
    for j, c in enumerate(cols):
        for i, v in c.items(): A[i][j] = v % P
    piv_cols = []
    r = 0
    for c in range(m):
        pr = next((i for i in range(r, nrows) if A[i][c]), None)
        if pr is None: continue
        A[r], A[pr] = A[pr], A[r]
        inv = pow(A[r][c], P - 2, P)
        A[r] = [x * inv % P for x in A[r]]
        for i in range(nrows):
            if i != r and A[i][c]:
                f = A[i][c]
                A[i] = [(x - f * y) % P for x, y in zip(A[i], A[r])]
        piv_cols.append(c); r += 1
        if r == nrows: break
    free = [c for c in range(m) if c not in piv_cols]
    out = []
    for fc in free:
        v = {fc: 1}
        for i, pc in enumerate(piv_cols):
            if A[i][fc]: v[pc] = (-A[i][fc]) % P
        out.append(v)
    return out


def lna_cartan(rel):
    n = len(rel) + 2
    lens = [int(c) for c in rel]
    C = sp.zeros(n, n)
    for i in range(n):
        for j in range(i, n):
            ok = all(not (lens[s] and s >= i and s + lens[s] <= j) for s in range(len(lens)))
            if ok: C[i, j] = 1
    return C


def coxeter(rel):
    C = lna_cartan(rel)
    Phi = -C.T * C.inv()
    x = sp.symbols('x')
    cp = Phi.charpoly(x).as_expr()
    fac = {}
    for f, e in sp.factor_list(cp)[1]:
        m = next((m for m in range(1, 400) if sp.expand(sp.cyclotomic_poly(m, x) - f) == 0), None)
        fac[m if m else str(sp.expand(f))] = e
    order = None
    if all(isinstance(k, int) for k in fac):
        L = 1
        for k in fac: L = lcm(L, k)
        order = L if (Phi ** L) == sp.eye(C.shape[0]) else 'not semisimple at lcm'
    return fac, order


def maximal_indices(fac):
    ks = [k for k in fac if isinstance(k, int)]
    return sorted(k for k in ks if not any(k != j and j % k == 0 for j in ks))


def uniserials(rel):
    C = lna_cartan(rel); n = C.shape[0]
    out = []
    for a in range(n):
        for e in range(a, n):
            if C[a, e]:
                out.append(((a, e), [1 if a <= i <= e else 0 for i in range(n)]))
    return out


def k0_periods(rel, which, PMAX):
    """for each uniserial dim vector d: least p <= PMAX with T^p d = +-d, T = class of tau on K0 (candidate 'which'),
    and the sign (-1)^r; None if no such p."""
    C = lna_cartan(rel)
    T = -C * C.T.inv() if which == 'CC-T' else -C.T * C.inv()
    T = [[int(v) for v in T.row(i)] for i in range(T.shape[0])]
    res = {}
    for key, d in uniserials(rel):
        v = d[:]
        for p in range(1, PMAX + 1):
            v = [sum(T[i][j] * v[j] for j in range(len(v))) for i in range(len(v))]
            if v == d: res[key] = (p, 0); break
            if v == [-x for x in d]: res[key] = (p, 1); break
        else:
            res[key] = None
    return res


def Nn(n, r):
    return str(r) * (n - r) + "0" * (r - 2)


RECORDED = {"050404400": [(8, 2), (6, 1)], "040404000": [(9, 1), (4, 1)], "45050400": [(7, 2), (6, 1)],
            Nn(14, 4): [(11, 2), (6, 1)], Nn(14, 6): [(11, 2), (6, 1)], Nn(15, 3): [(8, 1), (9, 1)],
            Nn(11, 4): [(15, 1)]}
# controls: (p, r) the K0 test must reject (no uniserial) where the Coxeter spectrum forbids them
WRONG = {Nn(14, 4): [(11, 1), (6, 2), (12, 1)], Nn(15, 3): [(8, 2), (9, 2), (16, 1)], "45050400": [(7, 1), (6, 2)]}

if __name__ == '__main__':
    NMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 30
    PMAX = 400
    print("== Fuchsian rings R(p1,p2,p3) = (+) S_{n w}: generator degrees, minimal relation degrees (<= %d) ==" % NMAX)
    for p in [(2, 3, 7), (2, 3, 8), (2, 3, 9), (2, 4, 5), (2, 3, 10), (2, 4, 8), (2, 5, 7), (2, 6, 6), (3, 3, 7),
              (3, 4, 6), (3, 5, 5), (4, 4, 5), (2, 3, 11), (2, 3, 12), (2, 4, 9), (2, 5, 8)]:
        g, D = Fuchsian(p).presentation(NMAX)
        kind = "hypersurface" if len(g) == 3 and len(D) == 1 else ("CI codim 2" if len(g) == 4 and len(D) == 2 else
               ("no relation <= %d" % NMAX if not D else "NOT CI: emb.dim %d, %d relations <= %d" % (len(g), len(D), NMAX)))
        print(p, "gens", g, "relations", D, "sum d - sum g =", sum(D) - sum(g), "|", kind)
    print("== Coxeter polynomials (Phi = -C^T C^-1), maximal cyclotomic indices ==")
    cases = [("050404400", "?"), ("040404000", "?"), ("45050400", "?"), (Nn(14, 4), "<2,5,7]"), (Nn(14, 6), "<2,5,7]"),
             (Nn(15, 3), "<2,3,10]"), (Nn(15, 8), "<2,3,10]"), (Nn(14, 5), "<2,6,6]"), (Nn(11, 4), "<2,4,5] hyp"),
             (Nn(14, 3), "<2,3,9] hyp"), (Nn(16, 8), "<2,3,11]"), (Nn(15, 7), "?")]
    for rel, typ in cases:
        fac, order = coxeter(rel)
        print(rel, "n=%d" % (len(rel) + 2), typ, fac, "order", order, "maximal", maximal_indices(fac))
    print("== K0 shadow: least p with tau^p [U] = (-1)^r [U] over uniserials U (p <= %d) ==" % PMAX)
    for which in ['CC-T', 'C-TC']:
        print("-- class of tau =", "-C C^-T" if which == 'CC-T' else "-C^T C^-1")
        for rel in list(RECORDED) + [Nn(16, 8), Nn(15, 7), Nn(14, 3), Nn(14, 5), Nn(15, 8)]:
            per = k0_periods(rel, which, PMAX)
            hist = {}
            for k, v in per.items(): hist[v] = hist.get(v, 0) + 1
            line = []
            for (p, r) in RECORDED.get(rel, []):
                ok = sum(1 for v in per.values() if v and p % v[0] == 0 and (p // v[0] * v[1]) % 2 == r % 2)
                line.append("(%d,%d):%d" % (p, r, ok))
            bad = []
            for (p, r) in WRONG.get(rel, []):
                ok = sum(1 for v in per.values() if v and p % v[0] == 0 and (p // v[0] * v[1]) % 2 == r % 2)
                bad.append("(%d,%d):%d" % (p, r, ok))
            print(rel, "uniserials", len(per), "K0 (p0, r mod 2) histogram", dict(sorted(hist.items(), key=str)),
                  "| recorded compatible", line, "| wrong", bad)
    print("== K0-short-period uniserials vs the returning uniserials of E-355 (rounds/138/maverick.md table) ==")
    E355 = {"050404400": {(8, 2): "1-5 2-3 5-9 9-11", (6, 1): "6-8"},
            "040404000": {(9, 1): "1-4 4-7 5-8 8-11", (4, 1): "2-3 9-10"},
            "45050400": {(7, 2): "1-3 3-8 8-10", (6, 1): "4-5 4-7 6-7"},
            Nn(14, 4): {(11, 2): "1-3 2-2 3-6 6-9 9-12 12-14 13-13", (6, 1): "4-5 10-11"},
            Nn(14, 6): {(11, 2): "1-5 2-2 4-4 5-10 10-14 11-11 13-13", (6, 1): "6-7 6-9 8-9"},
            Nn(15, 3): {(8, 1): "1-2 2-4 4-6 6-8 8-10 10-12 12-14 14-15", (9, 1): "5-5 11-11"}}
    for rel, fams in E355.items():
        per = k0_periods(rel, 'CC-T', PMAX)
        for (p, r), s in fams.items():
            mine = sorted("%d-%d" % (a + 1, e + 1) for (a, e), v in per.items() if v == (p, r % 2))
            theirs = sorted(s.split())
            print(rel, (p, r), "K0 set == returning set:", mine == theirs, "" if mine == theirs else (mine, theirs))
    print("== K0 orbits: uniserials U, U' joined when T^k [U] = +-[U'] for some k (necessary for one nu-orbit) ==")
    for rel in list(E355) + [Nn(15, 7), Nn(14, 3), Nn(11, 4), Nn(14, 5), Nn(15, 8)]:
        C = lna_cartan(rel)
        T = -C * C.T.inv()
        T = [[int(v) for v in T.row(i)] for i in range(T.shape[0])]
        per = k0_periods(rel, 'CC-T', PMAX)
        us = dict(uniserials(rel))
        byvec = {tuple(d): k for k, d in us.items()}
        groups = {}
        for k, d in us.items():
            if per[k] is None: continue
            v, orb = d[:], set()
            for _ in range(2 * per[k][0]):
                for w in (tuple(v), tuple(-x for x in v)):
                    if w in byvec: orb.add(byvec[w])
                v = [sum(T[i][j] * v[j] for j in range(len(v))) for i in range(len(v))]
            groups.setdefault(per[k], set()).add(frozenset(orb))
        print(rel, {pr: [len(g) for g in gs] for pr, gs in sorted(groups.items())}, "(K0 orbits per (p0, sign): sizes)")
    print("== retro-check: simples + projectives of N_14(5), N_15(3), N_15(8) with short K0 period (E-346: 10 of 28 at N_14(5)) ==")
    for rel in [Nn(14, 5), Nn(15, 3), Nn(15, 8)]:
        C = lna_cartan(rel); n = C.shape[0]
        per = k0_periods(rel, 'CC-T', PMAX)
        objs = [("S%d" % (i + 1), (i, i)) for i in range(n)] + [("P%d" % (i + 1), (i, max(j for j in range(n) if C[i, j]))) for i in range(n)]
        short = [(nm, per[k]) for nm, k in objs if per[k] and per[k][0] < 60]
        print(rel, "S+P:", len(objs), "short K0 period:", len(short), short)
