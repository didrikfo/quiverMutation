"""Round 157 maverick: bricks with an off-line Phi_2 class at N_16(7), built as cones of chain maps between the
linear chains of maverick_offline.py (H-033, D vs the line reading S').

An object Y is a *candidate* when its K0 class has only cyclotomic pieces, D says it returns (its signed period p0
divides a maximal index), and its Phi_2 part is nonzero and on neither family line. Lemma O (E-393) then says Y is
not nu-periodic: a periodic Y has one slope, and Hom^*(Y, Z) = 0 for Z of every other slope forces chi(Y, Z) = 0,
i.e. the Phi_2 part on the line of Y's own family (dim Phi_2 = 2, chi(w_f, w_f) != 0, chi(w_f, w_g) = 0).
The linear chains contain no candidate (maverick_offline.py cx). Here: all pairs (A, B) of chains and shifts i with
[B[i]] - [A] a candidate class; Hom_K(A, B[i]) in K^b(proj A) by linear algebra (chain maps modulo homotopy, mod P);
for each nonzero Hom a random f, the cone C(f), and dim End_K(C(f)). dim End = 1 means C(f) is a brick
(indecomposable). Candidate bricks are then iterated by nu to K with the cohomology return test of
maverick_offline.py (a return would contradict Lemma O).
Control (power): the same routine on pairs whose class is a family class (on-line, D-yes) must give bricks that
return; and dim End is checked against known values (a chain: 1; A + B direct sum: >= 2).
Usage (repo root): timeout 10m .venv/bin/python workshop/rounds/157/maverick_cones.py REL K [--maxpairs N] [--control] [--euler N]
     [--gen2 N [--cap2 M]] [--nucap N]  (gen2: N random chain-pair cones -> bricks; then brick/chain cones with off-line D-yes class)
"""
import sys, time, random, itertools
import numpy as np
import sympy as sp
sys.path.insert(0, "workshop/rounds/157")
from maverick_offline import setup, families, chains, load_nu  # noqa: E402

NU = None


def std(s, t): return t[0] <= s[0] <= t[1] <= s[1]     # nonzero map from interval module s to t


def cx_from_chain(c, alg):
    X = NU["Cx"]()
    for i, x in enumerate(c): X.T[-i] = [alg.proj(x)]
    for i in range(1, len(c)): X.D[-i] = np.array([[1]], dtype=np.int64)
    return X


def shift(X, i):
    """X[i]: degree k of X[i] is degree k + i of X; differential sign (-1)^i"""
    Y = NU["Cx"]()
    for k, ts in X.T.items(): Y.T[k - i] = list(ts)
    for k in X.degs():
        if k + 1 in X.T: Y.D[k - i] = ((-1) ** i * X.mat(k)) % NU["P"]
    return Y


def hom_space(X, Y):
    """chain maps X -> Y modulo homotopy: returns (basis of chain maps as dict-of-matrices list, dim Hom_K)."""
    P = NU["P"]
    degs = sorted(set(X.T) | set(Y.T))
    var = {}   # (k, b, a) -> index ; F^k[b, a] : X^k[a] -> Y^k[b]
    for k in degs:
        for a, s in enumerate(X.T.get(k, [])):
            for b, tt in enumerate(Y.T.get(k, [])):
                if std(s, tt): var[(k, b, a)] = len(var)
    hvar = {}  # H^k[b, a] : X^k[a] -> Y^{k-1}[b]
    for k in degs:
        for a, s in enumerate(X.T.get(k, [])):
            for b, tt in enumerate(Y.T.get(k - 1, [])):
                if std(s, tt): hvar[(k, b, a)] = len(hvar)
    if not var: return [], 0, var
    rows = []
    for k in degs:
        Xk, Yk1 = X.T.get(k, []), Y.T.get(k + 1, [])
        for a, s in enumerate(Xk):
            for b1, tt in enumerate(Yk1):
                if not std(s, tt): continue
                r = np.zeros(len(var), dtype=np.int64)
                if Yk1 and Y.T.get(k):   # dY^k F^k
                    dY = Y.mat(k)
                    for b, _ in enumerate(Y.T[k]):
                        if dY[b1, b] and (k, b, a) in var: r[var[(k, b, a)]] = (r[var[(k, b, a)]] + dY[b1, b]) % P
                if X.T.get(k + 1):        # - F^{k+1} dX^k
                    dX = X.mat(k)
                    for a1, _ in enumerate(X.T[k + 1]):
                        if dX[a1, a] and (k + 1, b1, a1) in var:
                            j = var[(k + 1, b1, a1)]; r[j] = (r[j] - dX[a1, a]) % P
                if r.any(): rows.append(r)
    Z = NU["nullspace"](np.array(rows, dtype=np.int64), len(var)) if rows else np.eye(len(var), dtype=np.int64)
    # null-homotopic maps: F^k = dY^{k-1} H^k + H^{k+1} dX^k
    cols = []
    for (k, b, a), hj in hvar.items():
        v = np.zeros(len(var), dtype=np.int64)
        # H^k[b, a]: X^k[a] -> Y^{k-1}[b]; contributes dY^{k-1}[b2, b] to F^k[b2, a]
        if Y.T.get(k):
            dY = Y.mat(k - 1)
            for b2, _ in enumerate(Y.T[k]):
                if dY[b2, b] and (k, b2, a) in var: v[var[(k, b2, a)]] = (v[var[(k, b2, a)]] + dY[b2, b]) % P
        # and H^k dX^{k-1}: F^{k-1}[b, a0] += H^k[b, a] dX^{k-1}[a, a0]
        if X.T.get(k - 1):
            dX = X.mat(k - 1)
            for a0, _ in enumerate(X.T[k - 1]):
                if dX[a, a0] and (k - 1, b, a0) in var: v[var[(k - 1, b, a0)]] = (v[var[(k - 1, b, a0)]] + dX[a, a0]) % P
        cols.append(v)
    rz = Z.shape[1]
    rh = NU["rank"](np.array(cols, dtype=np.int64)) if cols else 0
    return Z, rz - rh, var


def is_indec(X, tries=2):
    """X minimal. End_K(X) is local iff a generic chain map is lambda + nilpotent on the tops: null-homotopic maps and
    maps between different P_i lie in the radical, so only entries between equal types matter (mod P)."""
    P = NU["P"]
    Z, dim, var = hom_space(X, X)
    if dim <= 1: return dim == 1
    for _ in range(tries):
        f = (Z @ np.array([random.randrange(1, P) for _ in range(Z.shape[1])], dtype=object)) % P
        blocks = []
        for k in X.degs():
            Tk = X.T[k]
            for typ in set(Tk):
                idx = [a for a, t_ in enumerate(Tk) if t_ == typ]
                M = np.zeros((len(idx), len(idx)), dtype=object)
                for r, b in enumerate(idx):
                    for c_, a_ in enumerate(idx):
                        j = var.get((k, b, a_)); M[r, c_] = int(f[j]) if j is not None else 0
                blocks.append(M)
        tot = sum(int(np.trace(M)) for M in blocks) % P; size = sum(len(M) for M in blocks)
        lam = tot * pow(size, P - 2, P) % P
        for M in blocks:
            N = (M - lam * np.eye(len(M), dtype=object)) % P
            Q = np.eye(len(M), dtype=object)
            for _ in range(len(M)): Q = (Q.dot(N)) % P
            if any(int(x) for x in Q.flatten()): return False
    return True


def cone(X, Y, Fvec, var):
    """f: X -> Y chain map (vector over var); Cone = Y + X[1], d = [[dY, f], [0, -dX]]"""
    P = NU["P"]
    C = NU["Cx"]()
    degs = sorted(set(Y.T) | {k - 1 for k in X.T})
    for k in degs: C.T[k] = list(Y.T.get(k, [])) + list(X.T.get(k + 1, []))
    for k in degs:
        if k + 1 not in C.T: continue
        nY0, nY1 = len(Y.T.get(k, [])), len(Y.T.get(k + 1, []))
        M = np.zeros((len(C.T[k + 1]), len(C.T[k])), dtype=np.int64)
        if nY0 and nY1: M[:nY1, :nY0] = Y.mat(k)
        if X.T.get(k + 1) and X.T.get(k + 2): M[nY1:, nY0:] = (-X.mat(k + 1)) % P
        for (kk, b, a), j in var.items():
            if kk == k + 1 and Fvec[j]: M[b, nY0 + a] = Fvec[j]
        C.D[k] = M % P
    for k in list(C.T):
        if not C.T[k]: del C.T[k]
    return C


def main():
    global NU
    a = sys.argv[1:]
    rel, K = a[0], int(a[1])
    maxpairs = int(a[a.index('--maxpairs') + 1]) if '--maxpairs' in a else 10 ** 9
    control = '--control' in a
    random.seed(157)
    S = setup(rel); n, G = S['n'], S['G']
    NU = load_nu(None); alg = NU["Alg"](rel); NU["ALG"] = alg; NU["NV"] = alg.n
    fam = families(S)
    lines = {m: next(S['comps'](v)[2] for (_, v, _) in L if 2 in S['comps'](v)) for m, L in fam.items()}
    U = alg.U
    ch = chains(U, n, n)
    # chain classes in the piece basis (exact)
    def cls(c):
        v = sp.zeros(n, 1)
        for i, x in enumerate(c): v += (-1) ** i * sp.Matrix([1 if x <= j + 1 <= U[x] else 0 for j in range(n)])
        return v
    vecs = [cls(c) for c in ch]
    # exact piece coordinates (integer after one common denominator); p0 depends only on T (Phi semisimple, `arith`)
    from maverick_offline import arith_T
    Bm = sp.Matrix.hstack(*[b for k in S['pieces'] for b in S['pieces'][k]['basis']]); Bi = Bm.inv()
    offs = {}; o = 0
    for k in S['pieces']: offs[k] = (o, o + len(S['pieces'][k]['basis'])); o += len(S['pieces'][k]['basis'])
    crd = [Bi * v for v in vecs]
    den = sp.ilcm(*[x.q for c in crd for x in c])
    Cm = np.array([[int(x * den) for x in c] for c in crd], dtype=object)
    l2 = {m: (Bi * lines[m]) for m in lines}
    lo2, hi2 = offs[2]
    assert hi2 - lo2 == 2
    L2 = {m: (l2[m][lo2], l2[m][lo2 + 1]) for m in lines}
    for m in lines: assert all(l2[m][r] == 0 for r in range(n) if not lo2 <= r < hi2)
    def judge_c(c):
        T = tuple(sorted(k for k, (lo, hi) in offs.items() if any(c[lo:hi])))
        if not T or any(not isinstance(k, int) for k in T): return None
        q = arith_T(S['M'], T)[0]
        if not any(m % q == 0 for m in S['M']): return None
        if 2 not in T: return ('onl', T, q)
        x, y = c[lo2], c[lo2 + 1]
        on = [m for m in lines if x * L2[m][1] - y * L2[m][0] == 0]
        return ('off' if not on else 'onl', T, q)
    t0 = time.time()
    cand = []
    want = 'onl' if control else 'off'
    seenv = {}
    for ia, ib in itertools.product(range(len(ch)), repeat=2):
        for par in (0, 1):
            c = (-1) ** par * Cm[ib] - Cm[ia]
            key = tuple(c)
            if key not in seenv: seenv[key] = judge_c(c)
            j = seenv[key]
            if j and j[0] == want: cand.append((ia, ib, par, j))
    # cross-check judge_c against an exact sympy judge (period by iteration, line test by rank) on a sample
    def judge(v):
        comp = S['comps'](v)
        if not comp or any(not isinstance(k, int) for k in comp): return None
        T = tuple(sorted(comp)); w = v; q = None
        for r in range(1, 200):
            w = S['Phi'] * w
            if w == v or w == -v: q = r; break
        if q is None or not any(m % q == 0 for m in S['M']): return None
        if 2 not in comp: return ('onl', T, q)
        on = [m for m in lines if sp.Matrix.hstack(comp[2], lines[m]).rank() == 1]
        return ('off' if not on else 'onl', T, q)
    smp = random.sample(list(seenv), min(300, len(seenv)))
    for key in smp:
        v = Bm * sp.Matrix(list(key)) / den
        assert judge(v) == seenv[key], (key, judge(v), seenv[key])
    print("REL %s chains %d, distinct cone classes %d (judge cross-checked on %d), %s D-yes pairs (A, B, parity) %d  (%.0fs)" % (
        rel, len(ch), len(seenv), len(smp), want, len(cand), time.time() - t0), flush=True)
    from collections import Counter
    own = {}
    for (ia, ib, par, j) in cand:
        for x in (ia, ib):
            if x not in own: own[x] = judge_c(Cm[x])
    print("  the chains in these pairs, by their own verdict:", dict(Counter(own[ia] and (own[ia][0], own[ia][1]) for (ia, _, _, _) in cand)),
          "(A);", dict(Counter(own[ib] and (own[ib][0], own[ib][1]) for (_, ib, _, _) in cand)), "(B)")
    print("  by T:", dict(Counter(j[1] for (_, _, _, j) in cand)), "; all cone classes by verdict:", dict(Counter(None if j is None else j[0] for j in seenv.values())), flush=True)
    random.shuffle(cand)
    nhom = nbrick = npairs = 0; found = []
    for (ia, ib, par, j) in cand:
        if npairs >= maxpairs: break
        A = cx_from_chain(ch[ia], alg); B = cx_from_chain(ch[ib], alg)
        kA, kB = len(ch[ia]) - 1, len(ch[ib]) - 1
        for i in range(-kB - 1, kA + 2):      # Hom_K(A, B[i]) needs a degree in common
            if (i - par) % 2: continue
            npairs += 1
            Bi = shift(B, i)
            Z, dim, var = hom_space(A, Bi)
            if dim == 0: continue
            nhom += 1
            f = (Z @ np.array([random.randrange(1, NU["P"]) for _ in range(Z.shape[1])], dtype=object)) % NU["P"]
            f = np.array([int(x) for x in f], dtype=np.int64)
            Cn = cone(A, Bi, f, var); NU["check"](Cn); Cn = NU["minimise"](Cn); NU["check"](Cn)
            _, e, _ = hom_space(Cn, Cn)
            if e == 1:
                nbrick += 1
                found.append((ch[ia], ch[ib], i, j, Cn))
    print("pairs tried %d (with shifts), Hom_K != 0: %d, cones that are bricks: %d  (%.0fs)" % (npairs, nhom, nbrick, time.time() - t0), flush=True)
    if '--gen2' in a:
        N2 = int(a[a.index('--gen2') + 1]); cap2 = int(a[a.index('--cap2') + 1]) if '--cap2' in a else 2000
        P = NU["P"]
        def rnd_cone(X, Y):
            Z, dim, var = hom_space(X, Y)
            if dim == 0: return None, 0
            f = (Z @ np.array([random.randrange(1, P) for _ in range(Z.shape[1])], dtype=object)) % P
            f = np.array([int(x) for x in f], dtype=np.int64)
            Cn = cone(X, Y, f, var); NU["check"](Cn); Cn = NU["minimise"](Cn); NU["check"](Cn)
            return Cn, dim
        def span(X): ks = X.degs(); return ks[0], ks[-1]
        bricks = []; verd = Counter(); nh = 0
        for _ in range(N2):
            ia, ib = random.randrange(len(ch)), random.randrange(len(ch))
            kA, kB = len(ch[ia]) - 1, len(ch[ib]) - 1
            i = random.randrange(-kB - 1, kA + 2)
            Cn, dim = rnd_cone(cx_from_chain(ch[ia], alg), shift(cx_from_chain(ch[ib], alg), i))
            if Cn is None: continue
            nh += 1
            if not is_indec(Cn): continue
            c = (-1) ** (i % 2) * Cm[ib] - Cm[ia]
            jv = judge_c(c); verd[jv and (jv[0], jv[1])] += 1
            if jv: found.append((ch[ia], ch[ib], i, jv, Cn))      # D-yes indecomposable: nu-check it below
            if len(Cn.degs()) and sum(len(t) for t in Cn.T.values()) > 1: bricks.append((Cn, c, (ch[ia], ch[ib], i)))
        print("gen2 stage 1: %d random chain pairs, Hom != 0: %d, indecomposable cones (>1 term) %d; brick verdicts %s  (%.0fs)" % (
            N2, nh, len(bricks), dict(verd), time.time() - t0), flush=True)
        # stage 2: cones between a gen-2 brick and a chain whose class is an off-line D-yes class
        c2 = []
        for bi, (Xb, cb, _) in enumerate(bricks):
            lo, hi = span(Xb)
            for k, cc in enumerate(Cm):
                kc = len(ch[k]) - 1
                for i in range(-kc - 1 + lo, hi + 2):        # chain[i] meets the degrees of Xb (both directions)
                    for dirn in (0, 1):
                        cl = ((-1) ** (i % 2) * cc - cb) if dirn == 0 else (cb - cc * (-1) ** (i % 2))
                        # dirn 0: Xb -> chain[i], class [chain[i]] - [Xb]; dirn 1: chain[i] -> Xb, class [Xb] - [chain[i]]
                        key = tuple(cl)
                        if key not in seenv: seenv[key] = judge_c(cl)
                        jj = seenv[key]
                        if jj and jj[0] == 'off': c2.append((bi, k, i, dirn, jj))
        print("gen2 stage 2: (brick, chain, shift, direction) with an off-line D-yes cone class: %d (distinct classes now %d)" % (
            len(c2), len(seenv)), flush=True)
        random.shuffle(c2); nh2 = nb2 = 0
        for (bi, k, i, dirn, jj) in c2[:cap2]:
            Xb = bricks[bi][0]; Ci = shift(cx_from_chain(ch[k], alg), i)
            Cn, dim = rnd_cone(Xb, Ci) if dirn == 0 else rnd_cone(Ci, Xb)
            if Cn is None: continue
            nh2 += 1
            e = hom_space(Cn, Cn)[1]
            if e == 1 or is_indec(Cn):
                nb2 += 1; found.append((bricks[bi][2], ch[k], i, jj, Cn))
            print("    stage-2 cone: brick %s, chain %s [%d] dir %d, dim Hom %d, dim End %d, indecomposable %s" % (
                bricks[bi][2], ch[k], i, dirn, dim, e, e == 1 or is_indec(Cn)), flush=True)
        print("gen2 stage 2: tried %d, Hom != 0: %d, off-line D-yes INDECOMPOSABLES: %d  (%.0fs)" % (min(cap2, len(c2)), nh2, nb2, time.time() - t0), flush=True)
    # control on dim End
    A = cx_from_chain(ch[0], alg)
    print("dimEnd control: chain %s -> %d (expect 1)" % (ch[0], hom_space(A, A)[1]))
    nd = ni = 0
    for _ in range(40):
        ia, ib = random.randrange(len(ch)), random.randrange(len(ch))
        Zc = cone(cx_from_chain(ch[ia], alg), cx_from_chain(ch[ib], alg), np.zeros(10 ** 4, dtype=np.int64), {})
        Zc = NU["minimise"](Zc); nd += 1; ni += is_indec(Zc)
    print("is_indec control: %d direct sums A + B[1] of two chains, called indecomposable: %d (expect 0)" % (nd, ni))
    # Hom control: sum_i (-1)^i dim Hom_K(A, B[i]) must equal chi(A, B) = [A]^T C^{-T} [B]
    bad = 0; tested = 0
    for _ in range(int(a[a.index('--euler') + 1]) if '--euler' in a else 40):
        ia, ib = random.randrange(len(ch)), random.randrange(len(ch))
        A = cx_from_chain(ch[ia], alg); B = cx_from_chain(ch[ib], alg)
        tot = sum((1 if i % 2 == 0 else -1) * int(hom_space(A, shift(B, i))[1]) for i in range(-2 * n - 2, 2 * n + 3))
        ex = (vecs[ia].T * G * vecs[ib])[0]
        tested += 1; bad += int(tot != int(ex))
    print("Euler control: %d random chain pairs, sum (-1)^i dim Hom(A, B[i]) != chi(A, B) on %d" % (tested, bad), flush=True)
    nucap = int(a[a.index("--nucap") + 1]) if "--nucap" in a else 12
    nret = 0; firsts = Counter()
    for (ca, cb, i, j, Cn) in found[:nucap]:
        H0 = NU["cohom"](Cn); rets = []; Y = Cn
        for k in range(1, K + 1):
            Y = NU["nu"](Y); H = NU["cohom"](Y)
            if len(H) == len(H0):
                for sft in range(-6 * K - 3 * n, 6 * K + 3 * n + 1):
                    if H == {(vv, tt - sft): d for (vv, tt), d in H0.items()}:
                        rets.append((k, sft)); break
        print("  brick cone(A=%s -> B=%s [%d]) class %s T=%s p0=%d; terms %s; returns <= %d: %s  (%.0fs)" % (
            ca if not isinstance(ca[0], int) else '-'.join(map(str, ca)), '-'.join(map(str, cb)), i, j[0], j[1], j[2],
            {k: len(v) for k, v in sorted(Cn.T.items())}, K, rets[:3], time.time() - t0), flush=True)
        nret += bool(rets); firsts[(j[2], rets[0] if rets else None)] += 1
    print("nu-iterated %d of %d found objects; returned within K = %d: %d; (p0, first return (k, shift)): %s" % (
        min(nucap, len(found)), len(found), K, nret, dict(firsts)))


if __name__ == '__main__':
    main()
