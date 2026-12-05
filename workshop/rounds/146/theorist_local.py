"""Round 146 theorist: p-adic (mod p^k) check of the 223 plant (E-366 (3), workshop/rounds/143/skeptic_plant223.json).

Question: does an R in GL_11(Z_p) exist with R^T C_a R = C_b?  (Such R automatically has R Phi_b = Phi_a R.)
Any Z-solution lies in the saturated Z-lattice L = {R in M_11(Z): R Phi_b = Phi_a R} (rank 17, theorist_zcong.commutant),
so a Z_p-solution of the Z-problem's local version is a c in Z_p^17 with Q(c) := R(c)^T C_a R(c) = C_b, R(c) = sum c_i B_i.
(The F_p-commutant can be bigger than L/pL; using it, as skeptic_plant223.local did, can only give false YES.)

 level 1   all c in F_p^17 with Q(c) = C_b mod p (p = 2: direct; p = 3: split 8 + 9 coordinates, float BLAS, exact ints).
 lifting   c mod p^j -> c + p^j v, v in F_p^17: Q(c + p^j v) = Q(c) + p^j d_c(v) + p^2j Q(v), and 2j >= j+1, so
           v solves the LINEAR system d_c(v) = -(Q(c) - C_b)/p^j mod p, d_c(v) = B(v)^T C_a R(c) + R(c)^T C_a B(v).
           Depth-first over all lifts; a branch dies when the system is inconsistent.
 Hensel    Q(c) - C_b and d_c(v) lie in W_b = {X : X^T + X Phi_b = 0} (saturated).  If d_c mod p maps onto W_b/p at some
           solution c, every further lift exists, so a Z_p-solution exists (reported as 'smooth').
usage (repo root): timeout 10m .venv/bin/python -W ignore workshop/rounds/146/theorist_local.py [K2 K3]"""
import sys, json, time, itertools, random
import numpy as np, sympy as sp
sys.path.insert(0, "workshop/rounds/139"); sys.path.insert(0, "workshop/rounds/143")
import theorist_zcong as TZ

N = 11

def rank_mod(M, p):
    """rank over F_p of an integer numpy matrix, and (reduced rows, pivots)."""
    A = np.array(M, dtype=np.int64) % p; r = 0; piv = []
    for col in range(A.shape[1]):
        nz = [i for i in range(r, A.shape[0]) if A[i, col]]
        if not nz: continue
        A[[r, nz[0]]] = A[[nz[0], r]]; A[r] = (A[r] * pow(int(A[r, col]), -1, p)) % p
        for i in range(A.shape[0]):
            if i != r and A[i, col]: A[i] = (A[i] - A[i, col] * A[r]) % p
        piv.append(col); r += 1
        if r == A.shape[0]: break
    return r, A[:r], piv

def solve_mod(M, rhs, p):
    """All v with M v = rhs mod p: (particular, kernel basis) or None."""
    A = np.concatenate([np.array(M, dtype=np.int64) % p, (np.array(rhs, dtype=np.int64) % p)[:, None]], axis=1)
    r, R, piv = rank_mod(A, p)
    if piv and piv[-1] == A.shape[1] - 1: return None
    n = A.shape[1] - 1; x = np.zeros(n, dtype=np.int64)
    for i, c in enumerate(piv): x[c] = R[i, -1]
    free = [c for c in range(n) if c not in piv]; ker = []
    for f in free:
        k = np.zeros(n, dtype=np.int64); k[f] = 1
        for i, c in enumerate(piv): k[c] = (-R[i, f]) % p
        ker.append(k)
    return x, ker

class Problem:
    def __init__(self, Ca, Cb):
        self.Ca = np.array(Ca.tolist(), dtype=object); self.Cb = np.array(Cb.tolist(), dtype=object)
        Pa, Pb = TZ.phi(Ca), TZ.phi(Cb)
        self.B = [np.array(b.tolist(), dtype=object) for b in TZ.commutant(Pa, Pb)]; self.k = len(self.B)
        Pbn = np.array(Pb.tolist(), dtype=object)
        # W_b = {X : X^T + X Phi_b = 0}: integer kernel of a 121 x 121 system
        rows = []
        for i in range(N):
            for j in range(N):
                r = [0] * (N * N); r[j * N + i] += 1
                for t in range(N): r[i * N + t] += int(Pbn[t, j])
                rows.append(r)
        from sympy.polys.matrices import DomainMatrix
        self.wrank = N * N - DomainMatrix([[sp.QQ(v) for v in r] for r in rows], (N * N, N * N), sp.QQ).rank()
        # products M_ij = B_i^T C_a B_j (exact)
        self.M = [[(self.B[i].T.dot(self.Ca).dot(self.B[j])) for j in range(self.k)] for i in range(self.k)]
    def R(self, c): return sum((int(ci) * b for ci, b in zip(c, self.B)), np.zeros((N, N), dtype=object))
    def Q(self, c):
        R = self.R(c); return R.T.dot(self.Ca).dot(R)
    def dmat(self, c, p):
        """matrix (121 x k) of v -> B(v)^T C_a R + R^T C_a B(v), mod p."""
        R = self.R(c); X = self.Ca.dot(R); Y = R.T.dot(self.Ca)
        cols = [((b.T.dot(X) + Y.dot(b)) % p).reshape(-1) for b in self.B]
        return np.array(cols, dtype=np.int64).T

    def level1(self, p):
        k = self.k; Cb = np.array(self.Cb, dtype=np.int64) % p
        Mf = np.array([[np.array(self.M[i][j], dtype=np.int64).reshape(-1) for j in range(k)] for i in range(k)])  # k,k,121
        sols = []
        h = k // 2; g1, g2 = list(range(h)), list(range(h, k))
        A2 = np.array(list(itertools.product(range(p), repeat=len(g2))), dtype=np.int64)       # all c2
        M22 = Mf[np.ix_(g2, g2)]                                                                 # 9,9,121
        OP = (A2[:, :, None] * A2[:, None, :]).reshape(len(A2), -1).astype(float)
        Q2 = np.rint(OP @ M22.reshape(-1, N * N).astype(float)).astype(np.int64) % p   # exact (small ints)
        cross = (Mf[np.ix_(g1, g2)] + np.transpose(Mf[np.ix_(g2, g1)], (1, 0, 2))).astype(float)  # 8,9,121
        A2f = A2.astype(float); target = Cb.reshape(-1)
        for c1 in itertools.product(range(p), repeat=len(g1)):
            c1a = np.array(c1, dtype=float)
            Q1 = np.rint(np.einsum('i,j,ijx->x', c1a, c1a, Mf[np.ix_(g1, g1)].astype(float))).astype(np.int64)
            L = np.einsum('i,ijx->jx', c1a, cross)                                               # 9,121
            T = (np.rint(A2f @ L).astype(np.int64) + Q2 + Q1[None, :] - target[None, :]) % p
            hit = np.nonzero(~T.any(axis=1))[0]
            for a in hit: sols.append(tuple(c1) + tuple(int(v) for v in A2[a]))
        return sols

    def hensel_e(self, c, p):
        """max p-adic valuation of the invariant factors of the integer Jacobian D_c (121 x k), or None if rank < rank W_b.
        W_b is saturated, so these are the invariant factors of D_c as a map into W_b."""
        from sympy.matrices.normalforms import invariant_factors
        R = self.R(c); X = self.Ca.dot(R); Y = R.T.dot(self.Ca)
        D = sp.Matrix([[int(v) for v in (b.T.dot(X) + Y.dot(b)).reshape(-1)] for b in self.B]).T
        inv = [int(d) for d in invariant_factors(D) if int(d) != 0]
        if len(inv) < self.wrank: return None
        def v(d):
            t = 0
            while d % p == 0: d //= p; t += 1
            return t
        return max(v(d) for d in inv)

    def lift_dfs(self, sols1, p, K, cap=200000):
        """depth-first: is there a solution mod p^K over some level-1 solution?  Returns (found, nodes, smooth_level, stats)."""
        Cb = self.Cb; nodes = 0; stats = {}
        def rec(c, j):
            nonlocal nodes
            nodes += 1
            if nodes > cap: raise RuntimeError("cap")
            D = self.dmat(c, p); rk = rank_mod(D, p)[0]
            stats.setdefault(j, []).append(rk)
            if rk == self.wrank: return ('smooth', j, 0, c)
            if j >= 3:   # Newton/Hensel: rank 10 over Q_p, invariant factors of D_c divide p^e, Q(c) = C_b mod p^(2e+1)
                e = self.hensel_e(c, p)
                if e is not None and j >= 2 * e + 1: return ('hensel', j, e, c)
            if j == K: return ('reached', j, None, c)
            E = (self.Q(c) - Cb); assert all(int(x) % p ** j == 0 for x in E.reshape(-1))
            rhs = np.array([(-(int(x) // p ** j)) % p for x in E.reshape(-1)], dtype=np.int64)
            s = solve_mod(D, rhs, p)
            if s is None: return None
            x, ker = s
            for t in itertools.product(range(p), repeat=len(ker)):
                v = (x + sum((ti * kv for ti, kv in zip(t, ker)), np.zeros(self.k, dtype=np.int64))) % p
                c2 = tuple((int(ci) + p ** j * int(vi)) % p ** (j + 1) for ci, vi in zip(c, v))
                r = rec(c2, j + 1)
                if r: return r
            return None
        for c in sols1:
            r = rec(c, 1)
            if r: return r, nodes, stats
        return None, nodes, stats

def run(name, Ca, Cb, plist):
    t0 = time.time(); P = Problem(Ca, Cb)
    print("==", name, "| commutant rank", P.k, "| rank W_b", P.wrank, "| qS equal", TZ.qS_hist(Ca + Ca.T) == TZ.qS_hist(Cb + Cb.T), flush=True)
    for p, K in plist:
        t1 = time.time(); s1 = P.level1(p)
        print("  p=%d level-1 solutions in L/pL: %d (%.0fs)" % (p, len(s1), time.time() - t1), flush=True)
        if not s1: print("  p=%d: NO, no solution mod %d" % (p, p)); continue
        rk1 = sorted(set(rank_mod(P.dmat(c, p), p)[0] for c in s1[:50])); print("  rank of d_c over the first 50 level-1 solutions:", rk1, "of", P.wrank)
        try:
            r, nodes, stats = P.lift_dfs(s1, p, K)
        except RuntimeError:
            print("  p=%d: DFS cap hit, undecided" % p); continue
        if r is None: print("  p=%d: NO -- no solution mod %d^%d lifts to mod %d^%d (exhaustive, %d nodes)" % (p, p, 1, p, K, nodes))
        elif r[0] in ('smooth', 'hensel'): print("  p=%d: YES over Z_%d: solution mod %d^%d with Jacobian invariant factors dividing %d^%d, %d >= 2*%d+1 (Newton-Hensel), %d nodes; c = %s" % (p, p, p, r[1], p, r[2], r[1], r[2], nodes, list(r[3])))
        else: print("  p=%d: solution mod %d^%d exists (%d nodes; d_c ranks seen %s)" % (p, p, K, nodes, {j: sorted(set(v)) for j, v in stats.items()}))
    print("  (%.0fs)" % (time.time() - t0), flush=True)

def qs_control(Ca, seed=7, tries=150000):
    """first +-1 perturbation (K = 3) in the E-269 domain with the same charpoly and a DIFFERENT q_S (truth NO, elementary)."""
    random.seed(seed); A = np.array(Ca.tolist(), dtype=int); Sa = Ca + Ca.T; dSa = int(Sa.det()); qa = TZ.qS_hist(Sa)
    cpa = TZ.phi(Ca).charpoly().all_coeffs()
    for _ in range(tries):
        B = A.copy()
        for _k in range(3):
            i, j = random.randrange(N), random.randrange(N); B[i, j] += random.choice([-1, 1])
        if round(np.linalg.det(B)) != 1 or round(np.linalg.det(B + B.T)) != dSa or (np.linalg.eigvalsh(B + B.T) < 0).sum() != 1: continue
        Cb = sp.Matrix(B.tolist())
        if Cb.det() != 1 or TZ.phi(Cb).charpoly().all_coeffs() != cpa: continue
        if TZ.qS_hist(Cb + Cb.T) != qa and len(TZ.commutant(TZ.phi(Ca), TZ.phi(Cb))) == 17: return Cb
    return None

if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else "plant"; K2, K3 = (int(a) for a in sys.argv[2:4]) if len(sys.argv) > 3 else (6, 4)
    d = json.load(open("workshop/rounds/143/skeptic_plant223.json")); Ca = sp.Matrix(d["Ca"]); Cb = sp.Matrix(d["planted"][0])
    plist = [(2, K2), (3, K3)]
    if mode == "plant":
        x = sp.symbols('x'); print("chi =", sp.factor_list(TZ.phi(Ca).charpoly(x).as_expr()), "| det S =", (Ca + Ca.T).det())
        run("223 plant: C_a vs C_b", Ca, Cb, plist)
    elif mode == "yes":
        random.seed(146); U = sp.eye(N)
        for _ in range(2):   # 6 elementary moves made sympy's commutant step too slow (over 10 min)
            i, j = random.sample(range(N), 2); E = sp.eye(N); E[i, j] = random.choice([-1, 1]); U = U * E
        run("control YES: C_a vs disguise U^T C_a U", Ca, U.T * Ca * U, plist)
    elif mode == "qs":
        Cq = qs_control(Ca)
        run("control NO: q_S plant at the same base (diff %s)" % [(i, j, int(Ca[i, j]), int(Cq[i, j])) for i in range(N) for j in range(N) if Ca[i, j] != Cq[i, j]], Ca, Cq, plist)
