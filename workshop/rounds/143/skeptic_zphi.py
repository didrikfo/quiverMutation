"""Round 143 skeptic: q_S-independent Cartan-level invariants for F-055's NO side (H-024), and a planted pair.

Every invariant here is preserved by a Phi-equivariant Z-congruence (P in GL_n(Z), P^T C_b P = C_a, P Phi_a = Phi_b P),
by elementary algebra only (no Nikulin):
  M(f)   = SNF of f(Phi) for f an irreducible factor power of chi(Phi)    (Z[x]-module invariant; needs only P Phi_a = Phi_b P)
  K(f)   = Gram of S on the saturated lattice ker f(Phi)^e : SNF + q-histogram   (needs P to be an isometry AND equivariant)
  glue   = SNF of Z^n / (sum of the K(f))                                 (module invariant)
Coarse data = (key, signature, SNF(S), q_S histogram).  A pair with equal coarse data and a different fine invariant is
NOT Phi-equivariantly Z-congruent, hence (Ladkani chain, E-272/E-308) not derived equivalent -- a NO that uses neither q_S nor
Nikulin 1.13.3.

usage (repo root):
  timeout 10m .venv/bin/python -W ignore workshop/rounds/143/skeptic_zphi.py census N        # LNAs of one n, all key groups
  timeout 10m .venv/bin/python -W ignore workshop/rounds/143/skeptic_zphi.py plant SEED TRIES # planted non-LNA pairs, n = 11
"""
import sys, collections, itertools, time, random, hashlib
from fractions import Fraction
import numpy as np, sympy as sp
sys.path.insert(0, "workshop/rounds/139")
import theorist_zcong as TZ                      # cartan, phi, signature, qS_hist, zcong (E-356 rebuild)
from quivermutation import coxeterTables as ct
from quivermutation.quipuForms import quipuForAlmostSeparateLNA
x = sp.symbols("x")

def snf_diag(M):
    """Invariant factors (absolute, sorted, 1s dropped, zeros kept as 0) of an integer matrix, pure-int elimination."""
    A = [list(map(int, r)) for r in M]; m = len(A); n = len(A[0]) if m else 0; out = []; t = 0
    while t < min(m, n):
        piv = [(abs(A[i][j]), i, j) for i in range(t, m) for j in range(t, n) if A[i][j]]
        if not piv: break
        _, i, j = min(piv); A[t], A[i] = A[i], A[t]
        for r in A: r[t], r[j] = r[j], r[t]
        done = False
        while not done:
            done = True
            for i in range(t + 1, m):
                q = A[i][t] // A[t][t]
                if q: A[i] = [a - q * b for a, b in zip(A[i], A[t])]
                if A[i][t]: done = False
            for j in range(t + 1, n):
                q = A[t][j] // A[t][t]
                if q:
                    for r in A: r[j] -= q * r[t]
                if A[t][j]: done = False
            if not done:
                piv = [(abs(A[i][t]), i, t) for i in range(t, m) if A[i][t]] + [(abs(A[t][j]), t, j) for j in range(t, n) if A[t][j]]
                _, i, j = min(piv); A[t], A[i] = A[i], A[t]
                for r in A: r[t], r[j] = r[j], r[t]
            else:   # divisibility: if some entry of the rest is not divisible by the pivot, add its row and continue
                bad = [i for i in range(t + 1, m) for j in range(t + 1, n) if A[i][j] % A[t][t]]
                if bad: A[t] = [a + b for a, b in zip(A[t], A[bad[0]])]; done = False
        out.append(abs(A[t][t])); t += 1
    out += [0] * (min(m, n) - t)
    return tuple(sorted(d for d in out if d != 1))

def polyM(f, P):
    c = sp.Poly(f, x).all_coeffs(); n = P.shape[0]; R = sp.zeros(n, n)
    for a in c: R = R * P + int(a) * sp.eye(n)
    return R

def sat_kernel(A):
    """Z-basis (columns) of the saturated lattice ker A cap Z^n."""
    ns = A.nullspace()
    B = sp.Matrix.hstack(*[v * sp.ilcm(*[e.q for e in v]) for v in ns])
    # saturate: columns of B span a sublattice of ker; saturation = Q-span cap Z^n via Hermite of B^T
    from sympy.matrices.normalforms import smith_normal_decomp
    D, U, V = smith_normal_decomp(B, domain=sp.ZZ)   # D = U B V; saturated basis = first k columns of U^-1 scaled
    k = B.shape[1]; Ui = U.inv()
    return Ui[:, :k]

def qhist(G):
    G = sp.Matrix(G); n = G.shape[0]
    if G.det() == 0: return ("degenerate", snf_diag(G.tolist()))
    sn, h = TZ.qS_hist(G) if all(G[i, i] % 2 == 0 for i in range(n)) else (snf_diag(G.tolist()), "odd")
    return (sn, h)

def fine(C):
    P = TZ.phi(C); S = C + C.T; chi = sp.factor_list(P.charpoly(x).as_expr())[1]
    mod, pieces, Ks = [], [], []
    for f, e in sorted(chi, key=lambda t: str(t[0])):
        cof = sp.prod([g ** d for g, d in chi if g != f])
        mod.append((str(f), e, tuple(snf_diag(polyM(f ** k, P).tolist()) for k in range(1, e + 1)), snf_diag(polyM(cof, P).tolist())))
        K = sat_kernel(polyM(f ** e, P)); Ks.append(K)
        pieces.append((str(f), qhist(K.T * S * K)))
    glue = snf_diag(sp.Matrix.hstack(*Ks).tolist())
    return tuple(mod), tuple(pieces), glue

def coarse(C):
    S = C + C.T; return (TZ.signature(S), snf_diag(S.tolist()))

QKEY = {}
def qlabel(q):
    """Stable quipu label (sha1 of str(q), first 8 hex digits; r143 used Python's per-process string hash, not comparable
    across runs).  The first time a label is used, a KEY line prints label -> str(q)."""
    if q is None: return "none"
    lab = "Q" + hashlib.sha1(str(q).encode()).hexdigest()[:8]
    if lab not in QKEY: QKEY[lab] = str(q); print("KEY %s %s" % (lab, QKEY[lab]), flush=True)
    return lab

def census(N, lo=0, hi=10 ** 9):
    keys = ct.lnaKeys(N); groups = collections.defaultdict(list)
    for rl, k in keys.items(): groups[k].append(tuple(rl))
    t0 = time.time(); nsplit = nfine = 0
    for gi, (k, mem) in enumerate(sorted(groups.items(), key=lambda kv: (len(kv[1]), kv[0]))):
        if not lo <= gi < hi: continue
        by = collections.defaultdict(list); Cs = {}
        for rl in mem:
            Cs[rl] = TZ.cartan(N, rl); by[coarse(Cs[rl])].append(rl)
        for cd, rls in by.items():
            if len(rls) < 2: continue
            F = {rl: fine(Cs[rl]) for rl in rls}; quip = {rl: quipuForAlmostSeparateLNA(N, list(rl)) for rl in rls}
            detS = abs(int((Cs[rls[0]] + Cs[rls[0]].T).det()))
            Q = {rl: (TZ.qS_hist(Cs[rl] + Cs[rl].T) if 0 < detS <= 2000 else ("singular" if detS == 0 else "skip")) for rl in rls}
            cls = collections.defaultdict(list)
            for rl in rls: cls[(Q[rl], F[rl])].append(rl)
            byq = collections.defaultdict(list)
            for (qh, fv), v in cls.items(): byq[qh].append(v)
            for qh, parts in byq.items():
                if len(parts) > 1:
                    nfine += 1
                    print("FINE SPLIT inside one q_S class: g%d groupsize %d coarse %s |detS| %d parts %s" % (gi, len(mem), cd, detS,
                          [(len(v), v[0], sorted({str(quip[r]) for r in v})) for v in parts]), flush=True)
            print("CLASS g%d groupsize %d coarse %s |detS| %d members %d qS-classes %d fine-classes %d quipus %s %.0fs" % (gi, len(mem), cd, detS, len(rls),
                  len(byq), len(cls), dict(collections.Counter(qlabel(q) for q in quip.values())), time.time() - t0), flush=True)
    print("done", N, lo, hi, "fine splits inside a q_S class", nfine, "%.0fs" % (time.time() - t0))

if __name__ == "__main__":
    if sys.argv[1] == "census": census(*[int(a) for a in sys.argv[2:5]])

def charp(C):
    return tuple(int(round(v)) for v in np.poly(-np.linalg.inv(C.T.astype(float)) @ C.astype(float)))

def plant(rlstr, K, tries, seed, maxfine=6, maxsame=6, slacks=(0.5, 5)):
    """Perturb the LNA Cartan matrix C_a by K random +-1 entries; keep C' in E-269's domain with the SAME q_S histogram.
    Truth for a planted pair = a fine invariant differs (elementary, no q_S, no Nikulin) => no P exists => test must say NO."""
    N = len(rlstr) + 2; rl = tuple(int(c) for c in rlstr); random.seed(seed)
    Ca = TZ.cartan(N, rl); A = np.array(Ca.tolist(), dtype=int); Sa = Ca + Ca.T
    cpa = charp(A); dSa = int(Sa.det()); qa = TZ.qS_hist(Sa); fa = fine(Ca)
    print("base", rlstr, "N", N, "detS", dSa, "sig", TZ.signature(Sa), "pieces", [p[0] for p in fa[1]], flush=True)
    cat = collections.Counter(); seen = set(); difff, samef, qdiff = [], [], []
    for _ in range(tries):
        B = A.copy()
        for _k in range(K):
            i, j = random.randrange(N), random.randrange(N); B[i, j] += random.choice([-1, 1])
        kb = B.tobytes()
        if kb in seen: continue
        seen.add(kb)
        if round(np.linalg.det(B)) != 1: cat["det C"] += 1; continue
        if round(np.linalg.det(B + B.T)) != dSa: cat["det S"] += 1; continue
        if (np.linalg.eigvalsh(B + B.T) < 0).sum() != 1: cat["sig"] += 1; continue
        if charp(B) != cpa: cat["charpoly"] += 1; continue
        Cb = sp.Matrix(B.tolist())
        if Cb.det() != 1 or TZ.phi(Cb).charpoly(x) != TZ.phi(Ca).charpoly(x): cat["exact check"] += 1; continue
        if TZ.qS_hist(Cb + Cb.T) != qa:
            cat["in domain, q_S differs (E-314 kind)"] += 1
            if len(qdiff) < maxfine: qdiff.append(Cb)
            continue
        fb = fine(Cb)
        if fb != fa:
            cat["in domain, same q_S, FINE differs"] += 1
            if len(difff) < maxfine: difff.append((Cb, fb))
        else:
            cat["in domain, same q_S, same fine"] += 1
            if len(samef) < maxsame: samef.append(Cb)
    print("filter counts", dict(cat), flush=True)
    nno = 0
    for Cb, fb in difff:
        which = [k for k, (u, v) in enumerate(zip(fa, fb)) if u != v]
        rs = [TZ.zcong(N, Ca, Cb, s) for s in slacks]; no = not any(r["cong"] for r in rs); nno += no
        print("PLANTED (truth NO, fine part %s differs: %s -> %s) test: %s" % (["module", "pieces", "glue"][which[0]] if which else "?",
              fa[which[0]] if which[0] == 2 else "", fb[which[0]] if which[0] == 2 else "",
              [(s, r["cong"], r["nvec"], r["rank"]) for s, r in zip(slacks, rs)]), "diff", [(int(i), int(j), int(A[i, j]), int(Cb[i, j])) for i, j in zip(*np.nonzero(np.array(Cb.tolist(), dtype=int) - A))], flush=True)
        if which and which[0] == 1:
            for u, v in zip(fa[1], fb[1]):
                if u != v: print("   piece", u[0], "SNF", u[1][0], "->", v[1][0])
    nq = 0
    for Cb in qdiff:
        rs = [TZ.zcong(N, Ca, Cb, s) for s in slacks]; no = not any(r["cong"] for r in rs); nq += no
        print("q_S-PLANT (truth NO by q_S, elementary) test:", [(s, r["cong"], r["nvec"]) for s, r in zip(slacks, rs)], flush=True)
    nyes = 0
    for Cb in samef:
        rs = [TZ.zcong(N, Ca, Cb, s) for s in slacks]; nyes += any(r["cong"] for r in rs)
        print("SAME-FINE control (truth unknown unless YES): test", [(s, r["cong"], r["nvec"], r["nsol"]) for s, r in zip(slacks, rs)], flush=True)
    print("TALLY base", rlstr, "seed", seed, "qS_planted", len(qdiff), "qS_planted_NO", nq, "fine_planted", len(difff), "fine_planted_NO", nno, "same_fine_tested", len(samef), "YES", nyes, flush=True)

if __name__ == "__main__" and sys.argv[1] == "plant":
    a = sys.argv[2:]; plant(a[0], int(a[1]), int(a[2]), int(a[3]))

def join(N, lo, hi, full=120, sample=60, slack=0.5):
    """Inside every in-domain (signature (N-1,1)) class of equal (key, SNF(S), q_S): run the E-356 search rep vs members
    (all members if the class has <= full, else a seeded sample of `sample`).  A NO here would be a q_S-independent NO
    among real LNAs (the n = 12 group-of-140 kind)."""
    keys = ct.lnaKeys(N); groups = collections.defaultdict(list)
    for rl, k in keys.items(): groups[k].append(tuple(rl))
    t0 = time.time(); ntest = nno = nerr = 0; random.seed(143)
    for gi, (k, mem) in enumerate(sorted(groups.items(), key=lambda kv: (len(kv[1]), kv[0]))):
        if not lo <= gi < hi: continue
        Cs = {rl: TZ.cartan(N, rl) for rl in mem}
        if TZ.signature(Cs[mem[0]] + Cs[mem[0]].T) != (N - 1, 1): continue
        by = collections.defaultdict(list)
        for rl in mem: by[(snf_diag((Cs[rl] + Cs[rl].T).tolist()), TZ.qS_hist(Cs[rl] + Cs[rl].T))].append(rl)
        for cd, rls in by.items():
            rep = rls[0]; others = rls[1:] if len(rls) <= full else random.sample(rls[1:], sample)
            res = collections.Counter()
            for b in others:
                try: r = TZ.zcong(N, Cs[rep], Cs[b], slack); res[r["cong"]] += 1; nno += not r["cong"]
                except Exception as e: res["err:" + type(e).__name__] += 1; nerr += 1; continue
                if not r["cong"]: print("  SAME-qS NO:", rep, b, "nvec", r["nvec"], flush=True)
            ntest += len(others)
            print("JOIN g%d size %d SNF %s class %d tested %d %s %.0fs" % (gi, len(mem), cd[0], len(rls), len(others), dict(res), time.time() - t0), flush=True)
    print("done join", N, lo, hi, "tests", ntest, "NO", nno, "errors", nerr, "%.0fs" % (time.time() - t0))

if __name__ == "__main__" and sys.argv[1] == "join":
    join(*[int(a) for a in sys.argv[2:5]])
