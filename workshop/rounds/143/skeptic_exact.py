"""Round 143 skeptic, response to referee (theorist) items 3 and 6: the search-only NO of the 223 plant without the float
Cholesky / Fincke-Pohst.

Steps (same commutant lattice and same LLL basis as theorist_zcong.zcong):
 1. G_r at 60 digits (mpmath): eigenvectors p, q of Phi for lam, 1/lam at 60 digits, p scaled like numpy's (unit norm, same
    sign), q with S(p,q) = 1; H = S + (S(q-p))(S(q-p))^T; G_r[i,j] = tr(H_b^-1 X_i^T H_a X_j).  Prints max |G_r(float) - G_r(60)|,
    lambda_min, and the float Q error bound on the search region (referee's check, reproduced).
 2. Exact enumeration: G' = G_r(60) rounded to a rational with denominator 10^40, positive definite (exact LDL^T, all pivots > 0).
    All integer x with x^T G' x <= bound + slack + 1e-20 (rational LDL^T, Fincke-Pohst with every comparison done in Fractions).
    Since |G_r - G'| <= 1e-40 + (60-digit error) per entry and lambda_min > 0.9, the margin 1e-20 covers every x with
    true Q(x) <= bound.  Each x is then checked exactly (R Phi_b = Phi_a R, R^T C_a R = C_b, integers).
 What is still not exact: the 60-digit eigenvectors (an error estimate, not an interval bound).
usage (repo root): timeout 10m .venv/bin/python -W ignore workshop/rounds/143/skeptic_exact.py [plant223|g140] [slack]"""
import sys, math, time
from fractions import Fraction as Fr
import numpy as np, sympy as sp, mpmath as mp
sys.path.insert(0, "workshop/rounds/143"); sys.path.insert(0, "workshop/rounds/139")
import theorist_zcong as TZ
mp.mp.dps = 60

def mpm(M): return mp.matrix([[int(v) if v.is_integer else mp.mpf(int(v.p)) / int(v.q) for v in M.row(i)] for i in range(M.shape[0])])

def eig_pq_mp(S, P, p_np):
    """p, q at 60 digits, scaled like theorist_zcong.eig_pq (p unit norm with numpy's sign, S(p,q) = 1)."""
    E, V = mp.eig(mpm(P)); n = P.shape[0]
    real = [i for i in range(n) if abs(mp.im(E[i])) < mp.mpf(10) ** -30]
    i = max(real, key=lambda t: abs(mp.re(E[t]))); lam = mp.re(E[i])
    j = [t for t in real if abs(mp.re(E[t]) - 1 / lam) < mp.mpf(10) ** -30][0]
    p = mp.matrix([mp.re(V[r, i]) for r in range(n)]); q = mp.matrix([mp.re(V[r, j]) for r in range(n)])
    # refine by inverse iteration at 60 digits
    Pm = mpm(P)
    for _ in range(2):   # inverse iteration at 60 digits
        p = mp.lu_solve(Pm - (lam + mp.mpf(10) ** -45) * mp.eye(n), p); p = p / mp.norm(p)
        q = mp.lu_solve(Pm - (1 / lam + mp.mpf(10) ** -45) * mp.eye(n), q); q = q / mp.norm(q)
    if sum(float(p[r]) * p_np[r] for r in range(n)) < 0: p = -p
    Sm = mpm(S); c = (p.T * Sm * q)[0]; q = q / c
    res = max(mp.norm(Pm * p - lam * p), mp.norm(Pm * q - q / lam))
    return p, q, lam, Sm, res

def setup(n, Ca, Cb):
    Pa, Pb = TZ.phi(Ca), TZ.phi(Cb); Sa, Sb = Ca + Ca.T, Cb + Cb.T; f = lambda M: np.array(M.tolist(), dtype=float)
    pa, qa, lam = TZ.eig_pq(f(Sa), f(Pa)); pb, qb, _ = TZ.eig_pq(f(Sb), f(Pb))
    Ha = f(Sa) + np.outer(f(Sa) @ (qa - pa), f(Sa) @ (qa - pa)); Hb = f(Sb) + np.outer(f(Sb) @ (qb - pb), f(Sb) @ (qb - pb)); Hbi = np.linalg.inv(Hb)
    basis = TZ.commutant(Pa, Pb); k = len(basis); Bf = [f(B) for B in basis]
    G = np.array([[np.trace(Hbi @ Bi.T @ Ha @ Bj) for Bj in Bf] for Bi in Bf]); G = (G + G.T) / 2
    T, _ = TZ.lll_gram(G)
    Bi = [np.array(B.tolist(), dtype=object) for B in basis]
    Bt = [sum((int(T[i, j]) * Bi[i] for i in range(k)), np.zeros((n, n), dtype=object)) for j in range(k)]
    Btf = [B.astype(float) for B in Bt]
    Gr = np.array([[np.trace(Hbi @ X.T @ Ha @ Y) for Y in Btf] for X in Btf]); Gr = (Gr + Gr.T) / 2
    # 60 digits
    pA, qA, lamA, SA, rA = eig_pq_mp(Sa, Pa, pa); pB, qB, lamB, SB, rB = eig_pq_mp(Sb, Pb, pb)
    HA = SA + (SA * (qA - pA)) * (SA * (qA - pA)).T; HB = SB + (SB * (qB - pB)) * (SB * (qB - pB)).T; HBi = mp.inverse(HB)
    Bm = [mp.matrix([[int(v) for v in row] for row in B.tolist()]) for B in Bt]
    L = [HBi * X.T * HA for X in Bm]
    Gm = mp.matrix(k, k)
    for i in range(k):
        for j in range(i, k):
            M = L[i] * Bm[j]; Gm[i, j] = Gm[j, i] = sum(M[t, t] for t in range(n))
    return dict(Pa=Pa, Pb=Pb, Bt=Bt, Gr=Gr, Gm=Gm, lam=lamA, lam_diff=abs(lamA - lamB), res=max(rA, rB), k=k)

def ldl(G):
    k = len(G); D = [None] * k; Lm = [[Fr(0)] * k for _ in range(k)]
    for j in range(k):
        D[j] = G[j][j] - sum(Lm[j][t] ** 2 * D[t] for t in range(j))
        assert D[j] > 0, "G' not positive definite"
        Lm[j][j] = Fr(1)
        for i in range(j + 1, k): Lm[i][j] = (G[i][j] - sum(Lm[i][t] * Lm[j][t] * D[t] for t in range(j))) / D[j]
    return Lm, D

def exact_short(G, B):
    """All x != 0 (up to sign) with x^T G x <= B, G rational PD, exact.  x^T G x = sum_j D_j (sum_i L_ij x_i)^2 ; enumerate x_{k-1}..x_0."""
    Lm, D = ldl(G); k = len(G); x = [0] * k; out = []; nodes = [0]
    def rec(j, rem):   # coordinate y_j = x_j + sum_{i>j} L_ij x_i ; need D_j y_j^2 <= rem
        nodes[0] += 1
        c = -sum(Lm[i][j] * x[i] for i in range(j + 1, k)); r = math.sqrt(float(rem / D[j])) + 1e-6
        for t in range(math.floor(float(c) - r) - 1, math.ceil(float(c) + r) + 2):
            used = D[j] * (t - c) ** 2
            if used > rem: continue
            x[j] = t
            if j == 0:
                if any(x): out.append(tuple(x))
            else: rec(j - 1, rem - used)
        x[j] = 0
    rec(k - 1, B)
    seen, res = set(), []
    for v in out:
        if tuple(-a for a in v) not in seen: seen.add(v); res.append(v)
    return res, nodes[0]

def run(n, Ca, Cb, slack):
    t0 = time.time(); d = setup(n, Ca, Cb); k = d["k"]; Gm = d["Gm"]
    Gmf = np.array([[float(Gm[i, j]) for j in range(k)] for i in range(k)])
    err = float(np.max(np.abs(d["Gr"] - Gmf)))
    lmin = float(min(mp.eigsy(Gm)[0])); bound0 = n - 2 + float(d["lam"] + 1 / d["lam"])
    print("rank %d  eigen residual (60 digits) %.1e  |lam_a - lam_b| %.1e  max|G_r(float) - G_r(60)| %.2e  lambda_min %.4f" % (k, float(d["res"]), float(d["lam_diff"]), err, lmin))
    print("  float Q error on {Q <= %.3f}: <= k * err * Q / lambda_min = %.1e   (slack %.1f)" % (bound0 + slack, k * err * (bound0 + slack) / lmin, slack))
    Gq = [[Fr(int(mp.nint(Gm[i, j] * mp.mpf(10) ** 40)), 10 ** 40) for j in range(k)] for i in range(k)]
    B = Fr(mp.nstr(d["lam"] + 1 / d["lam"], 50)) + n - 2 + Fr(slack).limit_denominator(1000) + Fr(1, 10 ** 20)
    vecs, nodes = exact_short(Gq, B)
    Pa, Pb = np.array(d["Pa"].tolist(), dtype=object), np.array(d["Pb"].tolist(), dtype=object)
    Cai, Cbi = np.array(Ca.tolist(), dtype=object), np.array(Cb.tolist(), dtype=object); nsol = 0
    for v in vecs:
        R = sum((int(v[j]) * d["Bt"][j] for j in range(k)), np.zeros((n, n), dtype=object))
        assert (R.dot(Pb) == Pa.dot(R)).all()
        nsol += bool((R.T.dot(Cai).dot(R) == Cbi).all())
    print("  EXACT rational enumeration: bound %.6f (= n-2+lam+1/lam + slack + 1e-20), nodes %d, vectors %d, congruences %d -> %s  %.0fs"
          % (float(B), nodes, len(vecs), nsol, "YES" if nsol else "NO", time.time() - t0), flush=True)

if __name__ == "__main__":
    a = sys.argv[1:] or ["plant223"]; slack = float(a[1]) if len(a) > 1 else 0.5
    if a[0] == "plant223":
        import json; dd = json.load(open("workshop/rounds/143/skeptic_plant223.json"))
        Ca, Cb = sp.Matrix(dd["Ca"]), sp.Matrix(dd["planted"][0]); print("223 plant, n = 11, slack", slack); run(11, Ca, Cb, slack)
        print("control: base vs itself"); run(11, Ca, Ca, slack)
    elif a[0] == "g140":   # n = 12 group-of-140 open pair named by the referee
        Ca, Cb = TZ.cartan(12, (2, 2, 2, 3, 0, 2, 3, 0, 3, 0)), TZ.cartan(12, (2, 2, 3, 0, 3, 0, 2, 2, 3, 0))
        print("group of 140 pair, n = 12, slack", slack); run(12, Ca, Cb, slack)
