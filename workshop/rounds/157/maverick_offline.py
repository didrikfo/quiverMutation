"""Round 157 maverick: can any object at N_16(7) separate D from S_w, and what does an off-line complex do? (H-033)

Three parts, all K0 data rebuilt here from the library path algebra (quivermutation.invariants.cartanMatrix,
exact), sharing no code with rounds/145 maverick_k0scan or rounds/154 maverick_pieces:
  chi   : the chi types of E-391 recomputed: factor chi of Phi_nu = C^T C^{-1} (the K0 action of nu: [P_i] -> [I_i];
          columns of C are the [P_i], columns of C^T the [I_i]); primary pieces as kernels of f(Phi)^m; semisimplicity
          (ker f(Phi) = ker f(Phi)^m); families = uniserials whose signed period p0 divides exactly one maximal index;
          Euler form chi(x, y) = x^T C^{-T} y (chi(P_i, y) = y_i) on the family lines of the Phi_2 piece.
  arith : D vs S_w on ALL of K0: for every nonempty set T of cyclotomic pieces, a generic integer vector touching
          exactly T; its signed period p0 by iteration; D = [p0 | some m in M], S_w = [lcm T | some m in M].
          Exhaustive over K0 when Phi is semisimple on the cyclotomic part (the period depends only on T then).
          --plantSw: compare D with the wrong reading "lcm T | max M" instead (control: must disagree somewhere).
  cx    : linear chains Y = (P_xk -> ... -> P_x0), x0 < x1 < ..., every map nonzero, d^2 = 0 (indecomposable:
          each End(P_x) = k and a chain map is one scalar along nonzero maps; no homotopy since Hom(P_xi, P_x(i+1)) = 0): class [P_a] - [P_x], pieces, Phi_2 part on/off the family lines, D's verdict, the
          Lemma O (E-393) verdict, and nu iterated to K (rounds/135 maverick_nu2) with a cohomology return test.
Usage (repo root):
  .venv/bin/python workshop/rounds/157/maverick_offline.py chi REL [REL ...]
  .venv/bin/python workshop/rounds/157/maverick_offline.py arith REL [REL ...] [--plantSw]
  .venv/bin/python workshop/rounds/157/maverick_offline.py idx NMIN NMAX [--rad]  # which chi index sets COULD separate (all LNAs or N_n(r))
  timeout 10m .venv/bin/python workshop/rounds/157/maverick_offline.py cx REL K [--len L] [--allnu] [--only x0-x1-..] [--prime p]
     linear chains P_{xk} -> ... -> P_{x0} (<= L terms); nu is iterated only where D says yes unless --allnu
"""
import sys, time, itertools, math, random
import sympy as sp
from quivermutation import nakayama, invariants

t = sp.Symbol('t')


def lcm(*xs): return math.lcm(*xs) if xs else 1


def cyc_index(f):
    d = sp.degree(f, t)
    for k in range(1, 500):
        if sp.totient(k) == d and sp.expand(sp.cyclotomic_poly(k, t) - f) == 0: return k
    return None


def setup(rel):
    n = len(rel) + 2
    A = nakayama.LinearNakayamaAlgebra(n, [int(c, 36) for c in rel])
    C = sp.Matrix(invariants.cartanMatrix(A))          # column i = [P_i]
    Phi = -C.T * C.inv()                                # Coxeter = -[nu] on K0 (record's index convention)
    G = C.inv().T                                       # Euler form
    chi = sp.factor_list(Phi.charpoly(t).as_expr(), t)[1]
    pieces = {}
    for f, m in chi:
        k = cyc_index(sp.Poly(f, t).as_expr())
        key = k if k else 'nc%d' % sp.degree(f, t)
        fP = sp.zeros(n, n);
        for c in sp.Poly(f, t).all_coeffs(): fP = fP * Phi + c * sp.eye(n)
        K1 = (fP).nullspace(); Km = (fP ** m).nullspace()
        pieces[key] = dict(m=m, basis=Km, ss=(len(K1) == len(Km)))
    I = [k for k in pieces if isinstance(k, int)]
    M = sorted(k for k in I if not any(j != k and j % k == 0 for j in I))
    B = sp.Matrix.hstack(*[v for k in pieces for v in pieces[k]['basis']])
    Binv = B.inv()
    offs = {}; o = 0
    for k in pieces: offs[k] = (o, o + len(pieces[k]['basis'])); o += len(pieces[k]['basis'])
    def comps(v):
        c = Binv * v
        out = {}
        for k, (lo, hi) in offs.items():
            if any(c[i] != 0 for i in range(lo, hi)):
                out[k] = B[:, lo:hi] * c[lo:hi, :]
        return out
    return dict(n=n, C=C, Phi=Phi, G=G, pieces=pieces, I=I, M=M, comps=comps)


def p0(S, v, cap=3000):
    w = v
    for q in range(1, cap):
        w = S['Phi'] * w
        if w == v: return (q, 1)
        if w == -v: return (q, -1)
    return None


def unis(S):
    C, n = S['C'], S['n']
    return [(a, e) for a in range(n) for e in range(a, n) if C[e, a]]


def ivec(n, a, e): return sp.Matrix([1 if a <= i <= e else 0 for i in range(n)])


def families(S):
    fam = {}
    for (a, e) in unis(S):
        v = ivec(S['n'], a, e); p = p0(S, v)
        if p is None: continue
        Ds = [m for m in S['M'] if m % p[0] == 0]
        if len(Ds) == 1: fam.setdefault(Ds[0], []).append(((a + 1, e + 1), v, p))
    return fam


def cmd_chi(rels):
    for rel in rels:
        S = setup(rel)
        print("REL %s n=%d chi=%s M=%s semisimple=%s" % (rel, S['n'], {k: S['pieces'][k]['m'] for k in S['pieces']}, S['M'],
              all(S['pieces'][k]['ss'] for k in S['I'])))
        fam = families(S)
        lines = {}
        for m, L in fam.items():
            w2 = [S['comps'](v).get(2) for (_, v, _) in L]
            w2 = [w for w in w2 if w is not None]
            r = sp.Matrix.hstack(*w2).rank() if w2 else 0
            print("  family %d: %d uniserials, p0 %s, touching Phi_2: %d, Phi_2 span dim %d" % (
                m, len(L), sorted({p for (_, _, p) in L}), len(w2), r))
            if w2: lines[m] = w2[0]
        G = S['G']
        for f, g in itertools.product(lines, lines):
            print("    chi(w_%d, w_%d) = %s" % (f, g, (lines[f].T * G * lines[g])[0]))
        # cross-family chi on every pair of family uniserials (whole classes, all pieces)
        bad = tot = 0
        for f, g in itertools.permutations(fam, 2):
            for (_, x, _) in fam[f]:
                for (_, y, _) in fam[g]:
                    tot += 1; bad += (x.T * G * y)[0] != 0
        print("  cross-family ordered pairs %d, chi != 0 on %d" % (tot, bad))
        if 2 in S['pieces'] and len(S['pieces'][2]['basis']) == 2 and len(lines) == 2:
            (f, wf), (g, wg) = lines.items()
            lin = sp.Matrix.hstack(wf, wg).rank() == 2
            print("  Phi_2 dim 2; lines independent: %s; chi(w_f,w_f) != 0: %s, chi(w_g,w_g) != 0: %s" % (
                lin, (wf.T * G * wf)[0] != 0, (wg.T * G * wg)[0] != 0))


def verdicts(M, T, p):
    D = any(m % p[0] == 0 for m in M)
    Sw = any(m % lcm(*T) == 0 for m in M)
    return D, Sw


def arith_T(M, T):
    """signed period from the cyclotomic arithmetic (semisimple pieces): L, or L/2 with eps -1 when all k in T are
    even with one 2-adic valuation"""
    L = lcm(*T)
    v2 = {(k & -k) for k in T}
    if all(k % 2 == 0 for k in T) and len(v2) == 1: return (L // 2, -1)
    return (L, 1)


def cmd_arith(rels, plant):
    random.seed(157)
    for rel in rels:
        S = setup(rel); n = S['n']; I, M = S['I'], S['M']
        ss = all(S['pieces'][k]['ss'] for k in I)
        nd = 0; rows = []
        for r in range(1, len(I) + 1):
            for T in itertools.combinations(I, r):
                v = sp.zeros(n, 1)
                for k in T:
                    for b in S['pieces'][k]['basis']: v += random.randint(1, 9) * b
                den = sp.ilcm(*[x.q for x in v]); v = v * den
                assert sorted(S['comps'](v)) == sorted(T)
                p = p0(S, v)
                assert p == arith_T(M, T), (T, p, arith_T(M, T))
                D, Sw = verdicts(M, T, p)
                if plant: Sw = max(M) % lcm(*T) == 0
                nd += D != Sw
                rows.append((T, p, D, Sw))
        print("REL %s n=%d I=%s M=%s semisimple=%s subsets=%d D!=S_w%s: %d" % (
            rel, n, I, M, ss, len(rows), "(PLANT lcm|maxM)" if plant else "", nd))
        for (T, p, D, Sw) in rows:
            if D != Sw or len(rows) <= 31: print("   T=%-18s p0=%-9s D=%d S_w=%d%s" % (T, p, D, Sw, "  <== differ" if D != Sw else ""))


def separable(I):
    """index sets: is there T subset I (cyclotomic) with D != S_w by the arithmetic?"""
    M = [k for k in I if not any(j != k and j % k == 0 for j in I)]
    out = []
    for r in range(1, len(I) + 1):
        for T in itertools.combinations(sorted(I), r):
            p = arith_T(M, T)
            D, Sw = verdicts(M, T, p)
            if D != Sw: out.append(T)
    return out


def cmd_idx(nmin, nmax, rad=False):
    from quivermutation import coxeterTables
    print("control: separable([6, 10, 15]) = %s (must be non-empty); separable([2, 3, 6, 12, 14]) = %s" % (
        separable([6, 10, 15]), separable([2, 3, 6, 12, 14])))
    for n in range(nmin, nmax + 1):
        t0 = time.time()
        keys = {}
        rows = ([[r] * (n - r) + [0] * (r - 2) for r in range(2, n)] if rad else nakayama.allRelationLengths(n))
        for rl in rows:
            keys.setdefault(coxeterTables.lnaCoxeterKey(n, rl), rl)
        nsep = 0; ex = []
        for key, rl in keys.items():
            poly = sp.Poly(list(key), t)
            I = set()
            for f, m in sp.factor_list(poly.as_expr(), t)[1]:
                k = cyc_index(sp.Poly(f, t).as_expr())
                if k: I.add(k)
            sp_ = separable(sorted(I))
            if sp_:
                nsep += 1
                if len(ex) < 5: ex.append((''.join('%x' % c for c in rl), sorted(I), sp_[:3]))
        print("n=%d distinct chi %d, chi index sets admitting a D!=S_w class: %d  %s  (%.0fs)" % (n, len(keys), nsep, ex, time.time() - t0), flush=True)


# ---------------- complexes ----------------
def load_nu(prime):
    src = open("workshop/rounds/135/maverick_nu2.py").read().split("\nif __name__ == '__main__':")[0]
    NU = {}
    exec(compile(src, "maverick_nu2", "exec"), NU)
    if prime: NU["P"] = prime
    return NU


def chains(U, n, Lmax):
    """linear chains x0 < x1 < ... < xk, x_{i+1} <= U[x_i] (nonzero map P_{x_{i+1}} -> P_{x_i}) and
    x_{i+2} > U[x_i] (d^2 = 0); the complex P_{xk} -> ... -> P_{x0} in degrees -k..0, k >= 1"""
    out = []
    def rec(c):
        if len(c) >= 2: out.append(tuple(c))
        if len(c) == Lmax: return
        lo = c[-1] + 1 if len(c) < 2 else max(c[-1] + 1, U[c[-2]] + 1)
        for y in range(lo, U[c[-1]] + 1): rec(c + [y])
    for x0 in range(1, n + 1): rec([x0])
    return out


def cmd_cx(rel, K, Lmax, only, prime, allnu):
    import numpy as np
    S = setup(rel); n, G = S['n'], S['G']
    fam = families(S)
    lines = {m: next(S['comps'](v)[2] for (_, v, _) in L if 2 in S['comps'](v)) for m, L in fam.items()}
    famcls = {m: [v for (_, v, _) in L] for m, L in fam.items()}
    NU = load_nu(prime); alg = NU["Alg"](rel); NU["ALG"] = alg; NU["NV"] = alg.n
    U = alg.U
    cands = chains(U, n, Lmax)
    if only: cands = [tuple(map(int, s.split('-'))) for s in only.split(',')]
    print("REL %s n=%d M=%s families %s K=%d P=%d chains (<= %d terms) %d" % (
        rel, n, S['M'], {m: len(L) for m, L in fam.items()}, K, NU["P"], Lmax, len(cands)), flush=True)
    t0 = time.time(); summary = {}; seen = {}
    for c in cands:
        v = sp.zeros(n, 1)
        for i, x in enumerate(c):
            v += (-1) ** i * sp.Matrix([1 if x <= j + 1 <= U[x] else 0 for j in range(n)])
        X = NU["Cx"]()
        for i, x in enumerate(c): X.T[-i] = [alg.proj(x)]
        for i in range(1, len(c)): X.D[-i] = np.array([[1]], dtype=np.int64)
        NU["check"](X); H0 = NU["cohom"](X)
        module = {tt for (_, tt) in H0} == {0}
        comp = S['comps'](v); T = tuple(sorted(k for k in comp if isinstance(k, int)))
        nc = any(not isinstance(k, int) for k in comp)
        p = None if (nc or not T) else p0(S, v)
        D = (p is not None) and any(m % p[0] == 0 for m in S['M'])
        on = {m: (2 in comp) and sp.Matrix.hstack(comp[2], lines[m]).rank() == 1 for m in lines}
        offl = (2 in comp) and not any(on.values())
        # Lemma O (E-393): Y periodic of slope s => Hom^*(Y, Z) = 0, so chi(Y, Z) = chi(Z, Y) = 0, for Z of any other
        # slope. A family-m slope also needs p0 | m (K0). A third slope needs orthogonality to every family.
        orth = {m: all((v.T * G * z)[0] == 0 and (z.T * G * v)[0] == 0 for z in famcls[m]) for m in famcls}
        OK = [m for m in famcls if all(orth[g] for g in famcls if g != m) and p is not None and m % p[0] == 0]
        third = all(orth.values())
        rets = []
        if D or allnu:
            Y = X
            for k in range(1, K + 1):
                Y = NU["nu"](Y); H = NU["cohom"](Y)
                if len(H) == len(H0):
                    for sft in range(-3 * K - 3 * n, 3 * K + 3 * n + 1):
                        if H == {(vv, tt - sft): d for (vv, tt), d in H0.items()}:
                            rets.append((k, sft)); break
        key = (module, offl, D, bool(OK) or third, bool(rets) if (D or allnu) else None)
        summary[key] = summary.get(key, 0) + 1
        if D or offl and D:
            print("  Y%s %-16s T=%-16s p0=%-9s D=%d on=%s LemO=%s%s ret<=%d: %s  %.0fs" % (
                '-'.join(map(str, c)), ("module" if module else "complex") + (" OFF-LINE" if offl else ""), T, p, D,
                {m: int(b) for m, b in on.items()}, OK, "+3rd" if third else "", K, rets[:3], time.time() - t0), flush=True)
    print("SUMMARY (module, off-line, D-yes, LemmaO-allows, returned<=K [None = not iterated]): count  (%.0fs)" % (time.time() - t0))
    for k_, c_ in sorted(summary.items(), key=str): print("  ", k_, c_)


if __name__ == '__main__':
    a = sys.argv[1:]
    if a[0] == 'chi': cmd_chi(a[1:])
    elif a[0] == 'arith': cmd_arith([x for x in a[1:] if not x.startswith('--')], '--plantSw' in a)
    elif a[0] == 'idx': cmd_idx(int(a[1]), int(a[2]), '--rad' in a)
    elif a[0] == 'cx':
        only = None; prime = None
        if '--only' in a: i = a.index('--only'); only = a[i + 1]; del a[i:i + 2]
        if '--prime' in a: i = a.index('--prime'); prime = int(a[i + 1]); del a[i:i + 2]
        Lmax = 2
        if '--len' in a: i = a.index('--len'); Lmax = int(a[i + 1]); del a[i:i + 2]
        cmd_cx(a[1], int(a[2]), Lmax, only, prime, '--allnu' in a)
