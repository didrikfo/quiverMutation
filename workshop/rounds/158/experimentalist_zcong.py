"""Round 158 experimentalist: non-author replication of F-055 (E-269 / E-292 Cartan-level test) by a DIFFERENT search.

Question (same as E-269): is there R in GL_n(Z) with R^T C_a R = C_b ?  (Then R Phi_b = Phi_a R, Phi = -C^-T C.)
E-269 / E-356 enumerate the whole matrix R in the rank-r Phi-commutant lattice under a trace majorant.  This script does
not build the commutant at all.  It enumerates COLUMNS: for a solution R, x_g = R e_g is a vector of Z^n with
  (i)  x^T S_a Phi_a^k x = e_g^T S_b Phi_b^k e_g  for all k  (moments; S = C + C^T, Phi an S-isometry),
  (ii) M_a(x) = S_a(x,x) - 2 a b + a^2 + b^2 <= S_b(e_g,e_g) - 2 al_g be_g + s^2 al_g^2 + be_g^2 / s^2,
where p, q are the lam, 1/lam eigenvectors of Phi (S(p,q) = 1), a = S(x,q_a), b = S(x,p_a), al_g = S_b(e_g,q_b),
be_g = S_b(e_g,p_b), and R p_b = s p_a.  Replacing R by Phi_a^k R multiplies s by lam^k, so some solution has
s^2 in [sig, sig lam^2] (sig chosen by me); the right side of (ii) is convex in s^2, so its max is at an end.
Generators g are basis vectors e_g whose Phi_b-Krylov spaces span Q^n (one if Phi_b is cyclic, more if not:
rank-14 commutants at n = 12).  Candidates per generator by own Fincke-Pohst; cross moments
x_g^T S_a Phi_a^k x_h = e_g^T S_b Phi_b^k e_h (|k| < n) prune pairs; R = K_a K_b^-1 from Krylov bases, exact check.
A YES is an exact integer R.  A NO is: no candidate tuple survives (float bound + slack; FP tolerance 1e-7).

Own Cartan builder (asserted equal to coxeterTables.lnaCartanMatrix), own q_S (exact Fractions over the SNF group).
Pairs: E-292's rule re-run (skeptic_qsno.py: groups by size, the first member of the first two quipus; control =
first two members of the first quipu), keeping signature (n-1,1), equal |det S| and charpoly.

usage (repo root):  timeout 10m .venv/bin/python -W ignore workshop/rounds/158/experimentalist_zcong.py [slack] [N ...]
                    ... experimentalist_zcong.py plant [N]      planted-YES control (C_b = U^T C_a U, U random in SL_n(Z))
"""
import sys, time, math, random, collections, itertools
from fractions import Fraction
import numpy as np
import sympy as sp
from sympy.matrices.normalforms import smith_normal_decomp

# ---------------------------------------------------------------- algebra
def cartan(n, rl):
    """Kupisch route: row i (source i) is 1 on i..reach(i); reach(i) = last vertex before the first relation end at
    or after i.  Indices 0-based; C[target][source]."""
    ends = [None] * (n + 1)
    for s, l in enumerate(rl):
        if l: ends[s] = s + l          # relation from vertex s (0-based) of length l ends at s + l
    C = [[0] * n for _ in range(n)]
    best = n                            # exclusive reach
    for i in range(n - 1, -1, -1):
        if i < len(rl) and ends[i] is not None: best = min(best, ends[i])
        for j in range(i, best): C[j][i] = 1
    return C

def imat(M): return [list(map(int, r)) for r in M]
def mmul(A, B): return [[sum(A[i][k] * B[k][j] for k in range(len(B))) for j in range(len(B[0]))] for i in range(len(A))]
def tr(A): return [list(r) for r in zip(*A)]
def inv_unitri(C):
    M = sp.Matrix(C); I = M.inv(); assert all(v.q == 1 for v in I); return imat(I.tolist())

class Alg:
    def __init__(self, C):
        self.C = C; n = self.n = len(C)
        self.S = [[C[i][j] + C[j][i] for j in range(n)] for i in range(n)]
        CTi = inv_unitri(tr(C))
        self.Phi = [[-v for v in r] for r in mmul(CTi, C)]
        self.Phii = inv_unitri([[-v for v in r] for r in mmul(CTi, C)]) if False else imat((sp.Matrix(self.Phi).inv()).tolist())
        # powers Phi^k for |k| < n, as integer numpy object arrays
        P = np.array(self.Phi, dtype=object); Pi = np.array(self.Phii, dtype=object); I = np.eye(n, dtype=object) * 1
        self.pow = {0: np.array([[int(i == j) for j in range(n)] for i in range(n)], dtype=object)}
        for k in range(1, n + 1):
            self.pow[k] = self.pow[k - 1].dot(P); self.pow[-k] = self.pow[-k + 1].dot(Pi)
        self.So = np.array(self.S, dtype=object)
        self.SP = {k: self.So.dot(self.pow[k]) for k in self.pow}     # S Phi^k
        Sf = np.array(self.S, dtype=float); Pf = np.array(self.Phi, dtype=float)
        w, V = np.linalg.eig(Pf)
        real = [i for i in range(n) if abs(w[i].imag) < 1e-9]
        i = max(real, key=lambda t: w[t].real); lam = w[i].real
        j = min(real, key=lambda t: abs(w[t].real - 1 / lam))
        assert lam > 1 + 1e-6 and abs(w[j].real * lam - 1) < 1e-7
        p = V[:, i].real; q = V[:, j].real; q = q / (p @ Sf @ q)
        self.lam, self.p, self.q, self.Sf = lam, p, q, Sf
        d = Sf @ (q - p); self.M = Sf + np.outer(d, d)                     # M(x) = S(x,x) - 2ab + a^2 + b^2
        others = [abs(w[t]) for t in range(n) if t not in (i, j)]
        self.unit = max(abs(o - 1) for o in others) if others else 0.0     # all other eigenvalues on |z| = 1 ?

    def mom(self, x, y, k):   # x^T S Phi^k y
        return int(np.array(x, dtype=object).dot(self.SP[k]).dot(np.array(y, dtype=object)))

def signature(S):
    w = np.linalg.eigvalsh(np.array(S, dtype=float)); return int((w > 1e-9).sum()), int((w < -1e-9).sum())

def qS(S):
    """(invariant factors, histogram of x^T S x / 2 mod 1 over S^-1 Z^n / Z^n), exact."""
    n = len(S); D, U, V = smith_normal_decomp(sp.Matrix(S), domain=sp.ZZ)
    d = [abs(int(D[i, i])) for i in range(n)]; nz = [i for i in range(n) if d[i] > 1]
    G = (V.T * sp.Matrix(S) * V)
    h = collections.Counter()
    for z in itertools.product(*[range(d[i]) for i in nz]):
        v = sum(Fraction(z[a] * z[b] * int(G[nz[a], nz[b]]), d[nz[a]] * d[nz[b]]) for a in range(len(nz)) for b in range(len(nz)))
        h[(v / 2) % 1] += 1
    return tuple(sorted(d[i] for i in nz)), tuple(sorted(h.items()))

# ---------------------------------------------------------------- Fincke-Pohst on Z^n with Gram M
def short_vectors(M, bound, cap=2_000_000):
    n = M.shape[0]; L = np.linalg.cholesky(M)          # M = L L^T ; use Q = upper form
    # q_ii, q_ij from Cholesky: x^T M x = sum_i q_ii (x_i + sum_{j>i} q_ij x_j)^2
    Q = np.zeros((n, n)); A = M.copy()
    for i in range(n):
        Q[i, i] = A[i, i]
        for j in range(i + 1, n): Q[i, j] = A[i, j] / A[i, i]
        for j in range(i + 1, n):
            for k in range(j, n): A[j, k] -= Q[i, j] * Q[i, k] * Q[i, i]; A[k, j] = A[j, k]
    out = []; x = [0] * n
    def rec(i, rem):
        c = -sum(Q[i, j] * x[j] for j in range(i + 1, n))
        r = math.sqrt(max(rem, 0) / Q[i, i]) + 1e-7
        for v in range(math.ceil(c - r), math.floor(c + r) + 1):
            t = rem - Q[i, i] * (v - c) ** 2
            if t < -1e-7: continue
            x[i] = v
            if i == 0: out.append(list(x))
            else: rec(i - 1, t)
            if len(out) > cap: raise RuntimeError("cap")
        x[i] = 0
    rec(n - 1, bound)
    return out

# ---------------------------------------------------------------- the test
def krylov_rank(B, gens):
    n = B.n; vecs = []
    for g in gens:
        e = [int(i == g) for i in range(n)]
        for k in range(n): vecs.append(list(B.pow[k][:, g]))
    return sp.Matrix(vecs).rank()

def decide(A, B, slack=0.5, want_all=False):
    """Is there R in GL_n(Z) with R^T C_A R = C_B ?  Returns dict."""
    n = A.n; assert B.n == n and abs(A.lam - B.lam) < 1e-9
    lam = A.lam
    al = [float(B.Sf[g] @ B.q) for g in range(n)]; be = [float(B.Sf[g] @ B.p) for g in range(n)]
    Asum = sum(a * a for a in al); Bsum = sum(b * b for b in be)
    sig = math.sqrt(Bsum / Asum) / lam
    def bnd(g):
        f = lambda s2: B.S[g][g] - 2 * al[g] * be[g] + s2 * al[g] ** 2 + be[g] ** 2 / s2
        return max(f(sig), f(sig * lam * lam)) + slack
    # generators: greedy by bound until the Krylov spaces span
    order = sorted(range(n), key=bnd); gens = []
    for g in order:
        if krylov_rank(B, gens + [g]) > (krylov_rank(B, gens) if gens else 0): gens.append(g)
        if krylov_rank(B, gens) == n: break
    cands = {}; nvec = 0
    for g in gens:
        eg = [int(i == g) for i in range(n)]
        target = [B.mom(eg, eg, k) for k in range(n)]
        try: vs = short_vectors(A.M, bnd(g))
        except RuntimeError: return {"yes": None, "nsol": 0, "gens": len(gens), "nvec": -1, "ncand": ["cap"], "tuples": 0, "lam": lam, "R": None}
        nvec += len(vs)
        cands[g] = [v for v in vs if all(A.mom(v, v, k) == target[k] for k in range(n))]
    # cross-moment backtrack
    sols = []
    def ok(xs, gs):
        h = gs[-1]; xh = xs[-1]; eh = [int(i == h) for i in range(n)]
        for g, xg in zip(gs[:-1], xs[:-1]):
            eg = [int(i == g) for i in range(n)]
            for k in range(-(n - 1), n):
                if A.mom(xg, xh, k) != B.mom(eg, eh, k): return False
        return True
    # Krylov bases
    Kb_cols, Ka_idx = [], []
    for g in gens:
        for k in range(n):
            col = list(B.pow[k][:, g])
            if sp.Matrix(Kb_cols + [col]).rank() > len(Kb_cols): Kb_cols.append(col); Ka_idx.append((g, k))
            if len(Kb_cols) == n: break
        if len(Kb_cols) == n: break
    Kbinv = sp.Matrix(Kb_cols).T.inv()
    CA, CB = sp.Matrix(A.C), sp.Matrix(B.C)
    tuples = 0
    def rec(i, xs):
        nonlocal tuples
        if sols and not want_all: return
        if i == len(gens):
            tuples += 1
            X = {g: x for g, x in zip(gens, xs)}
            Ka = sp.Matrix([list(A.pow[k].dot(np.array(X[g], dtype=object))) for g, k in Ka_idx]).T
            R = Ka * Kbinv
            if all(v.q == 1 for v in R) and R.T * CA * R == CB: sols.append(R)
            return
        for x in cands[gens[i]]:
            if ok(xs + [x], gens[:i + 1]): rec(i + 1, xs + [x])
    rec(0, [])
    return {"yes": bool(sols), "nsol": len(sols), "gens": len(gens), "nvec": nvec,
            "ncand": [len(cands[g]) for g in gens], "tuples": tuples, "lam": lam, "R": sols[0] if sols else None}

# ---------------------------------------------------------------- pairs (E-292's rule)
def pairs(N):
    from quivermutation import coxeterTables as ct
    from quivermutation.quipuForms import quipuForAlmostSeparateLNA
    keys = ct.lnaKeys(N); groups = collections.defaultdict(list)
    for rl, k in keys.items(): groups[k].append(rl)
    out = []
    for k, v in sorted(groups.items(), key=lambda kv: len(kv[1])):
        q = collections.defaultdict(list)
        for rl in v:
            r = quipuForAlmostSeparateLNA(N, list(rl))
            if r is not None: q[r].append(tuple(rl))
        if len(q) < 2: continue
        qs = list(q); a = q[qs[0]][0]; b = q[qs[1]][0]; a2 = q[qs[0]][1] if len(q[qs[0]]) > 1 else None
        Ca, Cb = cartan(N, a), cartan(N, b)
        assert Ca == ct.lnaCartanMatrix(N, a) and Cb == ct.lnaCartanMatrix(N, b)
        out.append((len(v), a, b, a2))
    return out

def run(N, slack):
    for size, a, b, a2 in pairs(N):
        A, B = Alg(cartan(N, a)), Alg(cartan(N, b))
        if signature(A.S) != (N - 1, 1) or signature(B.S) != (N - 1, 1): continue
        if abs(sp.Matrix(A.S).det()) != abs(sp.Matrix(B.S).det()): continue
        if sp.Matrix(A.Phi).charpoly() != sp.Matrix(B.Phi).charpoly(): continue
        t = time.time()
        qa, qb = qS(A.S), qS(B.S)
        za, zb = zphi(A.Phi), zphi(B.Phi)
        r = decide(A, B, slack); rc = decide(A, Alg(cartan(N, a2)), slack) if a2 else None
        dig = lambda t: "".join(map(str, t))
        print(f"N={N} size={size} lam={A.lam:.4f} |detS|={abs(int(sp.Matrix(A.S).det()))} unitdev={max(A.unit, B.unit):.1e} "
              f"a={dig(a)} b={dig(b)} qS_differs={qa != qb} Zphi_differs={[i for i in range(len(FS)) if za[i] != zb[i]]} CROSS yes={r['yes']} gens={r['gens']} nvec={r['nvec']} "
              f"cand={r['ncand']} tuples={r['tuples']} | CTRL a2={dig(a2) if a2 else '-'} yes={rc['yes'] if rc else '-'} "
              f"cand={rc['ncand'] if rc else '-'} {time.time() - t:.1f}s", flush=True)

def zphi(Phi):
    """Conjugacy invariants of Phi in GL_n(Z), independent of S and q_S: the nontrivial invariant factors of f(Phi)
    for a fixed list of integer polynomials f (coefficients high to low)."""
    from sympy.matrices.normalforms import smith_normal_form
    out = []
    for f in FS:
        P = sp.Matrix(Phi); M = sp.zeros(P.shape[0])
        for c in f: M = M * P + c * sp.eye(P.shape[0])
        D = smith_normal_form(M, domain=sp.ZZ)
        out.append(tuple(sorted(abs(int(D[i, i])) for i in range(P.shape[0]) if abs(int(D[i, i])) != 1)))
    return tuple(out)
FS = [(1, 1), (1, -1), (1, 0, 1), (1, 1, 1), (1, -1, 1), (1, 1, -1), (1, 0, 0, 1), (1, 0, -2), (1, 0, 2)]

def plant(N, trials=2, seed=158):
    """Plants in non-LNA coordinates, U a random product of 3N elementary matrices (U in SL_n(Z)):
    YES-a: C_a vs U^T C_a U (truth YES, R = U);  YES-c: C_a vs U^T C_a2 U (truth YES, from the control);
    NO-b:  C_a vs U^T C_b U (truth NO: q_S of b differs from a's; U does not change q_S)."""
    rng = random.Random(seed); out = collections.Counter()
    for size, a, b, a2 in pairs(N):
        for t in range(trials):
            for kind, Cx in (("YES-a", cartan(N, a)), ("YES-c", cartan(N, a2) if a2 else None), ("NO-b", cartan(N, b))):
                if Cx is None: continue
                U = sp.eye(N)
                for _ in range(3 * N):
                    i, j = rng.sample(range(N), 2); E = sp.eye(N); E[i, j] = rng.choice([-1, 1]); U = U * E
                Cb = imat((U.T * sp.Matrix(Cx) * U).tolist())
                r = decide(Alg(cartan(N, a)), Alg(Cb), 0.5)
                out[(kind, r["yes"])] += 1
                print(f"PLANT {kind} N={N} size={size} a={''.join(map(str, a))} maxU={max(abs(int(v)) for v in U)} "
                      f"found={r['yes']} cand={r['ncand']}", flush=True)
    print("SUMMARY", N, dict(out), flush=True)

if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "plant":
        plant(int(sys.argv[2]) if len(sys.argv) > 2 else 9)
    else:
        slack = float(sys.argv[1]) if len(sys.argv) > 1 else 0.5
        for N in (list(map(int, sys.argv[2:])) or [9, 10, 11, 12]): run(N, slack)
