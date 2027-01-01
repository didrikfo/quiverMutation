"""H-010 round 170: what a gate-admitted step with J != 0, and an end-moving link, do to the end discriminant D (F-062).
For ANY algebra with Cartan matrix C (C[i][j] = dim of paths i -> j) and two marked vertices u, w (the unmutated P_u, P_w):
  chi_{p,q} = det(x C+^T + C+), C+ = C with p free vertices put before u and q after w;   D = chi_10 chi_01 - chi_00 chi_11.
  Dodgson (Desnanot-Jacobi) on the (n+2)-matrix M+ of pads (1,1):  D = beta * beta',  beta, beta' = the two off-diagonal n+1 minors.
A step is interior if it is not at u = 1 or w = n.  E = C(child) - R^T C(parent) R, R = the base change of the exchange triangle at v.
  maverick_jstep.py dodgson N          D = beta beta' and beta' = x^(n+1) beta(1/x) over Z[x], every row on n <= N vertices
  maverick_jstep.py steps N K [roots]  every distinct gate-admitted interior step met within K steps: J = 0 (control: D, beta, beta', chi_00
                                       must be kept) and J != 0 (kept? E? ); roots = comma list of rows, or iso (isolated pairs), or sample:SIZE:SEED; default all
  maverick_jstep.py jonly N K [roots]  the same, but D is computed at the J != 0 steps only (fast); prints the ratio D(child) / D(parent)
  maverick_jstep.py match N K roots    for each J != 0 step: the rows on N vertices with the same four chi_pq as the child (necessary for a J = 0
                                       walk child -> row), and the smallest overlap among them against the overlap of the root
  maverick_jstep.py links N K [roots]  end-moving links (vertices 1, n not mutated, but no longer the ends of the line reached), J = 0 paths:
                                       D of the new row with its true ends, and with the marks at the vertices where 1 and n now sit"""
import sys, time, random
from collections import Counter, defaultdict
from functools import lru_cache
from multiprocessing import Pool
sys.path.insert(0, "workshop/rounds/163"); sys.path.insert(0, ".")
import networkx as nx, sympy as sp
import maverick_marked as mm, maverick_link as ml
from quivermutation import lnaMoves as lm, mutation, pathAlgebra, nakayama, invariants
from sympy.polys.matrices import DomainMatrix
x = sp.symbols("x"); t0 = time.time(); RX = sp.ZZ[x]; X = RX.from_sympy(x)

def cart(A):
    """C[i][j] = dim of the paths i -> j, vertices 1..n (exact route of the library, transposed if needed)."""
    M = lm._quiet(invariants.integerCartanMatrix, A); n = len(M); o = sorted(A.quiver.nodes); assert o == list(range(1, n + 1))
    return tuple(tuple(int(M[j][i]) for j in range(n)) for i in range(n)) if ROWCOL else tuple(tuple(map(int, r)) for r in M)
ROWCOL = True
def pad(C, u, w):
    """one free vertex before u (row 0 = row u), one after w (last column = column w)"""
    n = len(C); P = [[1] + list(C[u]) + [C[u][w]]] + [[0] + list(C[i]) + [C[i][w]] for i in range(n)] + [[0] * (n + 1) + [1]]
    return P
def det(M): return sp.Poly(RX.to_sympy(DomainMatrix(M, (len(M), len(M)), RX).charpoly()[-1]) * (-1) ** len(M), x) if M else sp.Poly(1, x)
def minor(M, r, c): return [[v for j, v in enumerate(R) if j not in c] for i, R in enumerate(M) if i not in r]
@lru_cache(None)
def data(C, u, w):
    P = pad(C, u, w); N = len(P); M = [[X * P[j][i] + P[i][j] for j in range(N)] for i in range(N)]
    f = {}
    for p in (0, 1):
        for q in (0, 1):
            k = ([0] if not p else []) + ([N - 1] if not q else []); f[p, q] = det(minor(M, k, k))
    b1, b2 = det(minor(M, [0], [N - 1])), det(minor(M, [N - 1], [0])); D = f[1, 0] * f[0, 1] - f[0, 0] * f[1, 1]
    assert D == -b1 * b2 or D == b1 * b2
    return dict(chi=f[0, 0], Q=tuple(f[k] for k in sorted(f)), D=D, b=(b1, b2), sgn=1 if D == b1 * b2 else -1)
def step(A, s): return lm._quiet(mutation.quiverMutationAtVertices, lm._copy(A), [s])
def correction(A, CA, CB, s, side):
    """E = CB - R^T CA R; R: P_v -> -P_v + sum of P_j over the arrows v -> j (side True) or j -> v.  Which side belongs to s > 0 is
    fixed by the control E = 0 on the J = 0 steps."""
    v = abs(s) - 1; n = len(CA); m = [0] * n
    for a, b in [(e[0], e[1]) for e in A.quiver.edges]:
        if side(s) and a == v + 1: m[b - 1] += 1
        if not side(s) and b == v + 1: m[a - 1] += 1
    m[v] = -1
    R = [[(m[i] if j == v else (1 if i == j else 0)) for j in range(n)] for i in range(n)]
    return [[CB[i][j] - sum(R[a][i] * CA[a][b] * R[b][j] for a in range(n) for b in range(n)) for j in range(n)] for i in range(n)]

def walk(a):
    r, K = a; n = len(r) + 2; seen = {}; steps = {}; L = {}
    def go(A, CA, left, hist, nj):
        dual = lm._quiet(pathAlgebra.dualPathAlgebra, A)
        for v in range(2, n):
            for s in (v, -v):
                T = A if s > 0 else dual
                if not lm._quiet(mutation.mutationIsPossibleAtVertex, T, v): continue
                tl = bool(lm._quiet(mutation.isTiltingAtVertex, T, v)); B = step(A, s)
                if B is None: continue
                CB = cart(B); k = lm._stateKey(B); j = nj + (not tl); seq = hist + [s]
                e = (lm._stateKey(A), s, k)
                if e not in steps:
                    E = correction(A, CA, CB, s, lambda s: s > 0); steps[e] = (tl, CA, CB, seq, E, sorted((a[0], a[1]) for a in A.quiver.edges), str(A.rels))
                t = lm.asRelLengths(lm._copy(B), n)
                if t is not None:
                    o = list(nx.topological_sort(B.quiver)); q = (ml.name(t), o.index(1), o.index(n), bool(j))
                    if q not in L or len(seq) < len(L[q]): L[q] = seq
                key = (k, bool(j))
                if left == 1 or seen.get(key, -1) >= left - 1: continue
                seen[key] = left - 1; go(B, CB, left - 1, seq, j)
    A = nakayama.LinearNakayamaAlgebra(n, list(r)); C = cart(A); assert [list(c) for c in C] == ml.cartan(r).tolist(); go(A, C, K, [], 0)
    return ml.name(r), list(steps.items()), L
def isolated(n):
    """every isolated pair (l1, l2), overlap >= 2, with a free vertex on each side, one placement"""
    for l1 in range(3, n):
        for l2 in range(3, n):
            for g in range(1, l1 - 1):
                w = g + l2 + 1
                if g + l2 > l1 and w <= n - 2: r = [0] * (n - 2); r[(n - w) // 2] = l1; r[(n - w) // 2 + g] = l2; yield "".join(map(str, r))
def pool(N, K, roots):
    if roots == "iso": roots = ",".join(isolated(N))
    if roots and roots.startswith("sample"):
        _, k, seed = roots.split(":"); roots = ",".join(ml.name(r[:-1]) for r in random.Random(int(seed)).sample(list(mm.rows(N)), int(k)))
    R = [tuple(map(int, s)) for s in roots.split(",")] if roots else [tuple(int(v) for v in r[:-1]) for r in mm.rows(N)]
    with Pool(4) as p: yield from p.imap(walk, [(r, K) for r in R])
def rowQ(r): return data(tuple(map(tuple, ml.cartan([int(v) for v in r]).tolist())), 0, len(r) + 1)["Q"]
fs = lambda p: str(sp.factor(p.as_expr())) if not p.is_zero else "0"

if __name__ == "__main__":
    mode, N = sys.argv[1], int(sys.argv[2]); roots = sys.argv[4] if len(sys.argv) > 4 else None
    if mode == "dodgson":
        for n in range(4, N + 1):
            c = Counter()
            for r in mm.rows(n):
                d = data(tuple(map(tuple, ml.cartan(r[:-1]).tolist())), 0, n - 1); c["rows"] += 1; c["D != beta beta'"] += d["D"] != d["b"][0] * d["b"][1]
                rev = sp.Poly({(n + 1 - m,): v for (m,), v in d["b"][0].terms()}, x) if not d["b"][0].is_zero else d["b"][0]
                c["beta' != x^(n+1) beta(1/x)"] += rev != d["b"][1]; c["planted: beta' = x^n beta(1/x) fails"] += rev != d["b"][1] * sp.Poly(x, x)
            print("n", n, dict(c), round(time.time() - t0, 1), flush=True)
    elif mode == "links":
        pairs, c, rt, ex = {}, Counter(), Counter(), {}
        row = lambda s: tuple(map(tuple, ml.cartan([int(v) for v in s]).tolist())); red = lambda D: D.quo(sp.Poly(x ** min(m for (m,), _ in D.terms()), x)) if not D.is_zero else D
        for r, _, L in pool(N, int(sys.argv[3]), roots):
            for (t, p, q, j), seq in L.items():
                if j: c["links with a J != 0 step"] += 1; continue
                if (p, q) == (0, N - 1): continue
                a, e, k = data(row(r), 0, N - 1), data(row(t), 0, N - 1), data(row(t), p, q)
                c["(row, row, positions)"] += 1; c["carried marks: D kept"] += a["D"] == k["D"]; c["carried marks: all chi_pq kept"] += a["Q"] == k["Q"]; c["chi kept"] += a["chi"] == e["chi"]
                pairs.setdefault((r, t), (a["D"] != e["D"], a["D"], e["D"], set()))[3].add("both" if p and q < N - 1 else "source" if p else "sink")
        for (r, t), (ch, D0, D1, w) in pairs.items():
            w = "+".join(sorted(w)); c["pairs"] += 1; c["pairs, D(true ends) changed"] += ch; c["end moved: " + w + (", changed" if ch else ", kept")] += 1
            if ch:
                u, v = sp.cancel(red(D1).as_expr() / red(D0).as_expr()) if not D0.is_zero else sp.nan, 0; k = str(sp.factor(u)); rt[k] += 1; ex.setdefault(k, (r, t))
        print("n", N, "K", sys.argv[3], dict(c), round(time.time() - t0, 1)); print(len(rt), "ratios D(new ends)/D(old), up to a power of x:")
        for k, v in rt.most_common(): print("  ", v, k, "e.g.", *ex[k])
    elif mode == "match":
        R = [ml.name(r[:-1]) for r in mm.rows(N)]; T = defaultdict(list)
        with Pool(4) as p:
            for r, q in zip(R, p.imap(rowQ, R, 50)): T[q].append(r)
        g = defaultdict(list)
        for r, S, _ in pool(N, int(sys.argv[3]), roots):
            for e, (tl, CA, CB, seq, E, ar, rl) in S:
                if not tl: a, b = data(CA, 0, N - 1), data(CB, 0, N - 1); g[r, a["D"] == b["D"], b["Q"]].append(seq)
        for (r, kept, q), L in g.items():
            o = min((ml.ov(t) for t in T[q]), default=None)
            print(r, "overlap", ml.ov(r), "| steps", len(L), "e.g.", L[0], "| D", "kept" if kept else "changed", "| rows with the child's Q", len(T[q]), T[q][:10],
                  "| min overlap", o, "LOWER" if o is not None and max(o, 1) < ml.ov(r) else "", flush=True)
        print("n", N, "K", sys.argv[3], round(time.time() - t0, 1))
    elif mode == "jonly":
        c = Counter(); done = {}; rt = Counter(); ex = {}
        for r, S, _ in pool(N, int(sys.argv[3]), roots):
            for e, (tl, CA, CB, seq, E, ar, rl) in S:
                if e in done: continue
                done[e] = 1; c["J = 0" if tl else "J != 0"] += 1
                if tl: c["J = 0 with E != 0"] += any(v for R_ in E for v in R_); continue
                a, b = data(CA, 0, N - 1), data(CB, 0, N - 1); nz = tuple(sorted(v for R_ in E for v in R_ if v))
                k = ("0" if b["D"].is_zero else "from 0") if a["D"].is_zero or b["D"].is_zero else str(sp.factor(b["D"].as_expr() / a["D"].as_expr()))
                if a["D"].is_zero and b["D"].is_zero: k = "0 to 0"
                k = (k, "chi " + ("kept" if a["chi"] == b["chi"] else "changed"), "E", nz); rt[k] += 1; ex.setdefault(k, []).append((r, seq)); c["from " + r] += 1
        print("n", N, "K", sys.argv[3], "roots", roots or "all", dict(c), round(time.time() - t0, 1))
        for k, v in rt.most_common(): print("  ", v, *k, "e.g.", *ex[k][0], ex[k][-1][0], flush=True)
    elif mode == "steps":
        c = Counter(); done = {}
        for r, S, _ in pool(N, int(sys.argv[3]), roots):
            for e, (tl, CA, CB, seq, E, ar, rl) in S:
                if e in done: continue
                done[e] = 1; a, b = data(CA, 0, N - 1), data(CB, 0, N - 1); z = all(v == 0 for R_ in E for v in R_)
                k = "J=0" if tl else "J!=0"; c[k, "steps"] += 1; c[k, "E = 0"] += z
                for q in ("D", "b", "Q", "chi"): c[k, q + " kept"] += a[q] == b[q]
                if not tl:
                    nz = {(i + 1, j + 1): v for i, R_ in enumerate(E) for j, v in enumerate(R_) if v}
                    print(r, seq, "depth", len(seq), "| E", nz, "| D", "KEPT" if a["D"] == b["D"] else "changed", "chi", "kept" if a["chi"] == b["chi"] else "changed",
                          "| parent b,b'", fs(a["b"][0]), ";", fs(a["b"][1]), "| child", fs(b["b"][0]), ";", fs(b["b"][1]), "| arrows", ar, rl, flush=True)
        print("n", N, "K", sys.argv[3], "roots", roots or "all", {" ".join(k): v for k, v in sorted(c.items())}, round(time.time() - t0, 1))
