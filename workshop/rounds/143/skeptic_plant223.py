"""Round 143 skeptic: the one same-q_S, same-fine-invariant planted matrix on which the E-356 search says NO (base LNA 223040030, n = 11,
seed 7, K = 3, 150000 tries of skeptic_zphi.plant).  Re-finds it, prints it, reruns the search at larger slack, and looks for a LOCAL
obstruction: does a Phi-equivariant congruence R^T C_a R = C_b, R Phi_b = Phi_a R exist mod p^k (p | det S)?  None mod p^k => truth NO,
independent of the search, of q_S and of Nikulin.
usage (repo root): timeout 10m .venv/bin/python -W ignore workshop/rounds/143/skeptic_plant223.py [find|local p k|slack s]"""
import sys, json, random, itertools, collections, time
import numpy as np, sympy as sp
sys.path.insert(0, "workshop/rounds/143"); sys.path.insert(0, "workshop/rounds/139")
import skeptic_zphi as Z, theorist_zcong as TZ
N = 11; RL = (2, 2, 3, 0, 4, 0, 0, 3, 0); FILE = "workshop/rounds/143/skeptic_plant223.json"

def find():
    random.seed(7); Ca = TZ.cartan(N, RL); A = np.array(Ca.tolist(), dtype=int); cpa = Z.charp(A); dSa = int((Ca + Ca.T).det())
    qa = TZ.qS_hist(Ca + Ca.T); fa = Z.fine(Ca); seen = set(); out = []
    for _ in range(150000):
        B = A.copy()
        for _k in range(3):
            i, j = random.randrange(N), random.randrange(N); B[i, j] += random.choice([-1, 1])
        kb = B.tobytes()
        if kb in seen: continue
        seen.add(kb)
        if round(np.linalg.det(B)) != 1 or round(np.linalg.det(B + B.T)) != dSa or (np.linalg.eigvalsh(B + B.T) < 0).sum() != 1 or Z.charp(B) != cpa: continue
        Cb = sp.Matrix(B.tolist())
        if Cb.det() != 1 or TZ.phi(Cb).charpoly() != TZ.phi(Ca).charpoly() or TZ.qS_hist(Cb + Cb.T) != qa or Z.fine(Cb) != fa: continue
        r = TZ.zcong(N, Ca, Cb, 0.5)
        print("same-q_S same-fine perturbation: search", r["cong"], "diff", [(int(i), int(j), int(A[i, j]), int(B[i, j])) for i, j in zip(*np.nonzero(B - A))], flush=True)
        if not r["cong"]: out.append(B.tolist())
    json.dump(dict(base=RL, Ca=A.tolist(), planted=out), open(FILE, "w")); print("saved", len(out))

def load():
    d = json.load(open(FILE)); return sp.Matrix(d["Ca"]), [sp.Matrix(b) for b in d["planted"]]

def local(p, k):
    """Solve R Phi_b = Phi_a R and R^T C_a R = C_b over Z/p^k: commutant mod p^k by brute force over a basis of the
    Z-commutant is NOT enough (the mod-p commutant can be bigger), so use the F_p-commutant and lift."""
    Ca, Bs = load(); m = p ** k
    for Cb in Bs:
        Pa, Pb = TZ.phi(Ca), TZ.phi(Cb)
        # F_p-commutant basis, then all R mod p with R^T Ca R = Cb mod p and det R != 0 mod p
        rows = []
        for i in range(N):
            for j in range(N):
                r = [0] * (N * N)
                for t in range(N): r[i * N + t] += int(Pb[t, j]); r[t * N + j] -= int(Pa[i, t])
                rows.append(r)
        M = sp.Matrix(rows).applyfunc(lambda v: v % p)
        from sympy.polys.matrices import DomainMatrix
        from sympy.polys.domains import GF
        dm = DomainMatrix([[GF(p)(int(v)) for v in r] for r in M.tolist()], M.shape, GF(p))
        ns = dm.nullspace().to_Matrix()
        basis = [sp.Matrix(N, N, [int(v) % p for v in ns.row(i)]) for i in range(ns.shape[0])]
        dim = len(basis); print("p", p, "F_p-commutant dim", dim, "Z-commutant rank", len(TZ.commutant(Pa, Pb)), flush=True)
        if p ** dim > 3 * 10 ** 6: print("  too big to enumerate"); continue
        Cai = np.array(Ca.tolist(), dtype=np.int64) % p; Cbi = np.array(Cb.tolist(), dtype=np.int64) % p
        Bn = [np.array(b.tolist(), dtype=np.int64) for b in basis]; sols = 0; t0 = time.time()
        for coef in itertools.product(range(p), repeat=dim):
            R = sum(c * b for c, b in zip(coef, Bn)) % p
            if ((R.T @ Cai @ R) % p == Cbi).all() and round(np.linalg.det(R.astype(float))) % p != 0: sols += 1
        print("  mod-%d equivariant congruences found: %d (%.0fs)" % (p, sols, time.time() - t0), flush=True)

if __name__ == "__main__":
    a = sys.argv[1:] or ["find"]
    if a[0] == "find": find()
    elif a[0] == "slack":
        Ca, Bs = load()
        for Cb in Bs:
            for s in map(float, a[1:]): r = TZ.zcong(N, Ca, Cb, s); print("slack", s, "cong", r["cong"], "nvec", r["nvec"], "nsol", r["nsol"], "rank", r["rank"], "bound %.3f" % r["bound"], flush=True)
    elif a[0] == "local": local(int(a[1]), int(a[2]))
    elif a[0] == "consistency":   # swap roles; and a random unimodular disguise U^T Cb U must be YES against Cb, NO against Ca
        Ca, Bs = load(); Cb = Bs[0]; random.seed(143)
        print("swap  (Cb, Ca) slack 5:", TZ.zcong(N, Cb, Ca, 5)["cong"])
        for t in range(3):
            U = sp.eye(N)
            for _ in range(4):
                i, j = random.sample(range(N), 2); E = sp.eye(N); E[i, j] = random.choice([-1, 1]); U = U * E
            D = U.T * Cb * U
            try: print("disguise", t, "vs Cb (expect True):", TZ.zcong(N, Cb, D, 5)["cong"], " vs Ca (expect False):", TZ.zcong(N, Ca, D, 5)["cong"], flush=True)
            except Exception as e: print("disguise", t, "float failure", type(e).__name__)
    elif a[0] == "module":   # is Phi_a GL_n(Z)-conjugate to Phi_b?  find R in the commutant with det R = +-1 (exact), ignoring the form
        Ca, Bs = load(); Cb = Bs[0]; Pa, Pb = TZ.phi(Ca), TZ.phi(Cb); B = TZ.commutant(Pa, Pb); k = len(B)
        Bf = [np.array(b.tolist(), dtype=float) for b in B]; G = np.array([[np.sum(X * Y) for Y in Bf] for X in Bf]); T, _ = TZ.lll_gram(G)
        Bt = [sum((int(T[i, j]) * np.array(B[i].tolist(), dtype=object) for i in range(k)), np.zeros((N, N), dtype=object)) for j in range(k)]
        Gr = np.array([[np.sum(X.astype(float) * Y.astype(float)) for Y in Bt] for X in Bt])
        for c in TZ.short_vectors(Gr, 45):
            R = sp.Matrix(sum((int(c[j]) * Bt[j] for j in range(k)), np.zeros((N, N), dtype=object)).tolist())
            if abs(R.det()) == 1:
                print("module iso: exact det", R.det(), "R Pb == Pa R", R * Pb == Pa * R, "R^T Ca R == Cb", R.T * Ca * R == Cb); break
