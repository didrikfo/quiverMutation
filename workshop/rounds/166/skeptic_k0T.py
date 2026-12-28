"""Round 166 skeptic: the parts of E-415 that need no nu code (integer matrices only), and Theorem T's check at misspelt strings.
H = Hom(P_x, P_y) dims, N = H^-1 H^T (nu on K0), e = [E], T = 1 - sum_j e_j e_j^T H.  Theorem T forces, for the exceptional p-cycle of E and p1 = p + 1:
  Euler form of (e_i, e_j) = 1, +-1, 0 for j = i, i + 1, other;   N^p1 T = +-1.
usage (repo root): timeout 10m .venv/bin/python workshop/rounds/166/skeptic_k0T.py four | neigh 1|2 [NAME ..] | select N | returns
  four    both identities at the four algebras, at every uniserial of K0 period p; and plants (one e_j dropped, p1 - 1, p1 + 1)
  neigh   all misspellings with k digits: K0 filter (any p <= 40), then the full check of theorist_twist.py's code where K0 passes
  select  own count of the LNAs with Phi of finite order, by number of maximal cyclotomic indices (E-415's 1, 103, 1 202, 9 997, 280)"""
import math, sys
from collections import Counter
from itertools import product
import numpy as np
sys.path[:0] = ["workshop/rounds/166"]; import skeptic_guard as G

def data(rel):
    n, P = G.paths(rel); H = np.zeros((n, n), dtype=np.int64)
    for a, b in P: H[a - 1, b - 1] = 1
    Hi = np.rint(np.linalg.inv(H)).astype(np.int64); assert (Hi @ H == np.eye(n)).all()
    low = [min(a for a in range(1, y + 1) if (a, y) in P) for y in range(1, n + 1)]; U = {}
    for x, y in sorted(P):
        v = np.zeros(n, dtype=np.int64); s, a, b = 1, x, y
        while a <= b: v[b - 1] += s; a, b, s = low[b - 1], a - 1, -s
        U[x, y] = v
    return n, H, Hi @ H.T, U

def k0(n, H, N, v, pmax=40):
    """minimal p with N^p v = +-v, and (cycle by Euler form, N^(p+1) T = +-1)"""
    O = [v]
    while len(O) <= pmax:
        w = N @ O[-1]
        if (w == v).all() or (w == -v).all(): break
        O.append(w)
    else: return None
    p = len(O); B = np.array(O).T; M = B.T @ H @ B
    cyc = p > 1 and all((M[i, j] == 1) if i == j else (abs(M[i, j]) == 1 if j == (i + 1) % p else M[i, j] == 0) for i in range(p) for j in range(p))
    return p, cyc, B
def scalar(X): return X[0, 0] if abs(X[0, 0]) == 1 and (X == X[0, 0] * np.eye(len(X))).all() else 0
def T(H, B): return np.eye(len(H), dtype=np.int64) - B @ B.T @ H

def four():
    for name, (p, q) in {"N_15(3)": (8, 9), "N_15(8)": (8, 9), "N_14(4)": (11, 13), "N_14(6)": (11, 13)}.items():
        n, H, N, U = data(G.string(name)); ok = []; c = Counter(); pw = lambda k: np.linalg.matrix_power(N, k)
        for e, v in U.items():
            r = k0(n, H, N, v)
            if r is None: continue
            c[r[0], bool(r[1]), int(scalar(pw(r[0] + 1) @ T(H, r[2])))] += 1
            if r[0] == p and r[1]: ok.append((e, r[2]))
        s = [scalar(pw(p + 1) @ T(H, B)) for _, B in ok]
        pl = Counter(); [pl.update({"drop one": int(scalar(pw(p + 1) @ T(H, np.delete(B, j, 1))) != 0)}) for _, B in ok for j in range(p)]
        for _, B in ok: pl.update({"p1-1": int(scalar(pw(p) @ T(H, B)) != 0), "p1+1": int(scalar(pw(p + 2) @ T(H, B)) != 0)})
        print(name, "period %d, Euler cycle: %s; N^%d T = (-1)^%d at all: %s; plants passing: %s; (period, cycle, sign): %s" % (p, [e for e, _ in ok], p + 1, q + 1, set(s) == {(-1) ** (q + 1)}, dict(pl), dict(c)))

def neigh(k, names):
    import skeptic_twist as S
    seen = {G.paths(G.string(m)) for m in G.NAMES}
    for name in names or G.NAMES:
        tot = Counter(); hits = []
        for d in G.neigh(G.string(name), k):
            if G.illegal(d) or G.paths(d) in seen: continue
            seen.add(G.paths(d)); n, H, N, U = data(d); tot["algebras"] += 1; good = []
            for e, v in U.items():
                r = k0(n, H, N, v)
                if r and r[1] and scalar(np.linalg.matrix_power(N, r[0] + 1) @ T(H, r[2])): good.append((e, r[0]))
            if not good: continue
            tot["K0 passes"] += 1; ns = S.engine(d); al = ns["al"]; res = []
            for (x, y), p in good:
                E = S.orbit(ns, x, y, p); v, q = S.compare(al, E[0], S.K.nu(al, E[-1]))
                if v != "same": res.append("no return"); continue
                if S.cycleWrong(ns, E): res.append("(i) NO"); continue
                P = [({0: [i]}, {}) for i in range(1, n + 1)]
                g = sum(S.verdict(ns, E, X, S.comps(ns, E, X), p + 1, q + 1) == "YES" for X in P)
                res.append("YES (%d,%d)" % (p, q) if g == n else "(ii) %d/%d" % (g, n))
            tot["YES" if any(r[0] == "Y" for r in res) else "NO"] += 1; hits.append((d, dict(Counter(res))))
        print(name, "%d digits:" % k, dict(tot)); [print("    ", *h) for h in hits]; sys.stdout.flush()

def select(n):
    """Phi^L = 1 modulo two primes, L = lcm of all m with phi(m) <= n; then the indices from the traces: tr Phi^k = sum_i m_i c_i(k); Phi = -N"""
    phi = lambda m: sum(math.gcd(m, a) == 1 for a in range(1, m + 1)); idx = [m for m in range(1, 8 * n) if phi(m) <= n]; L = math.lcm(*idx)
    rows = [((), 0)]                                                          # admissible rows as in the library: starts and ends of the relations both increase
    for i in range(1, n - 1): rows = [(r + (c,), i + c if c else last) for r, last in rows for c in [0] + list(range(2, n - i + 1)) if not c or i + c > last]
    rows = [r for r, _ in rows]; tot = Counter(); memo = {}
    for s in range(0, len(rows), 20000):
        R = rows[s:s + 20000]; H = np.zeros((len(R), n, n), dtype=np.int64)
        for a, r in enumerate(R):
            e = n + 1
            for i in range(n, 0, -1):
                if i <= n - 2 and r[i - 1]: e = min(e, i + r[i - 1])
                H[a, i - 1, i - 1:e - 1] = 1
        Hi = np.rint(np.linalg.inv(H)).astype(np.int64); assert (Hi @ H == np.eye(n)).all(); N = Hi @ H.transpose(0, 2, 1); fin = np.ones(len(R), bool)
        for P in (67108859, 33554393):
            X = np.broadcast_to(np.eye(n, dtype=np.int64), N.shape); B = N % P; e = L
            while e:
                if e & 1: X = X @ B % P
                B = B @ B % P; e >>= 1
            fin &= (X == np.eye(n)).all((1, 2))
        F = -N[fin]; X = F; tr = []
        for k in range(1, 8 * n): tr.append(np.trace(X, axis1=1, axis2=2)); X = X @ F
        assert abs(X).max() < 10 ** 6                                         # finite order: entries stay bounded
        for t in map(tuple, np.array(tr).T):
            if t not in memo: memo[t] = maximal(t, idx, n)
            tot[memo[t]] += 1
    print("n = %d: %d LNAs; Phi of finite order: %d; by number of maximal indices %s" % (n, len(rows), sum(tot.values()), ({m: sum(v for k, v in tot.items() if len(k) == m) for m in {len(k) for k in tot}})))
    print("   two or more:", {k: v for k, v in sorted(tot.items()) if len(k) > 1})
def maximal(t, idx, n):
    ram = lambda m, k: sum(math.cos(2 * math.pi * a * k / m) for a in range(1, m + 1) if math.gcd(a, m) == 1)
    A = np.array([[ram(m, k) for m in idx] for k in range(1, len(t) + 1)]); x = np.linalg.lstsq(A, np.array(t, float), rcond=None)[0]; z = np.rint(x)
    assert abs(x - z).max() < 1e-6 and (z >= 0).all() and abs(A @ z - t).max() < 1e-6
    I = [m for m, c in zip(idx, z) if c]; return tuple(m for m in I if not any(j != m and j % m == 0 for j in I))
def returns():
    """the E of every hit of neigh 1 and of the four: do they return at the same (p, q) in my round-159 code (stable category, no complexes)?"""
    sys.path[:0] = ["workshop/rounds/159", "workshop/rounds/165"]; import skeptic_nu3 as N3; from toolsmith_hom import opposite; import skeptic_twist as S
    tot = Counter()
    for name in G.NAMES:
        for d in [G.string(name)] + list(G.neigh(G.string(name), 1)):
            if G.illegal(d): continue
            n, H, N, U = data(d); o = opposite(d); al = None                    # theorist_sk.A(d) is the opposite algebra of d, vertices read backwards
            for (x, y), v in U.items():
                r = k0(n, H, N, v)
                if not (r and r[1] and scalar(np.linalg.matrix_power(N, r[0] + 1) @ T(H, r[2]))): continue
                al = al or S.engine(d); e = al["uni"](x, y); q = S.compare(al["al"], e, S.K.pw(al["al"], e, r[0]))[1]
                w = N3.first_return(N3.Alg(o), n + 1 - y, n + 1 - x, 2 * (r[0] + q) + 4, 4000)[0]; tot["agree" if w == (r[0], q) else "DIFFER %s [%d,%d] %s %s" % (d, x, y, w, (r[0], q))] += 1
    print("returns of E in two nu codes:", dict(tot))
if __name__ == "__main__":
    a = sys.argv[1:]; sys.argv = ["x"]
    four() if a[0] == "four" else returns() if a[0] == "returns" else neigh(int(a[1]), a[2:]) if a[0] == "neigh" else select(int(a[1]))
