"""Round 154 maverick: K0 scan, D vs the slope reading S, on every periodic uniserial (H-033; prereg maverick_prereg.md).

T(X) = set of cyclotomic indices k of chi whose primary piece the class v = [X] touches (h_k(Phi) v != 0 mod two
primes, h_k = chi / Phi_k^{m_k}; invertible on the k-part).  M = maximal indices (rounds/145 analyse).  A piece k
is SHARED if it divides >= 2 maximal indices.
  D    : returns iff p0 | m for some m in M                          (E-364 / E-370)
  S_pc : piece-level S: each primary piece one rate, a shared piece given the rate of ONE family (the largest m it
         divides); returns iff all touched pieces get one rate       (r147 S read literally on K0 pieces)
  S_w  : shared pieces are wildcards; returns iff lcm T(X) | m for some m in M   (the only rate assignment read off chi)
Counted per uniserial: D != S_w (predicted impossible unless eps = -1 and v2(m) = v2(L) - 1, see submission),
D != S_pc, and "shared-only" rows (|M| >= 2, every touched piece shared: D says return, no family is determined).
Usage (repo root):
  .venv/bin/python workshop/rounds/154/maverick_dscan.py all N [--plan] [--show K] [--shard LO HI]
  .venv/bin/python workshop/rounds/154/maverick_dscan.py rad NMIN NMAX
  .venv/bin/python workshop/rounds/154/maverick_dscan.py one REL
  .venv/bin/python workshop/rounds/154/maverick_dscan.py all N --plantD   # control: D replaced by "p0 | max(M)"
"""
import sys, time, math
from functools import reduce
import numpy as np
import sympy as sp

sys.path.insert(0, "workshop/rounds/145")
import maverick_k0scan as K  # noqa: E402

PR = K.PR
_CY = {}


def cyc(k):
    if k not in _CY:
        _CY[k] = [int(c) for c in sp.Poly(sp.cyclotomic_poly(k, sp.Symbol('t')), sp.Symbol('t')).all_coeffs()]
    return _CY[k]


def pmul(a, b):
    r = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            r[i + j] += x * y
    return r


def pdiv(a, b):  # exact division of integer polys (leading coeff of b is 1), highest degree first
    a = list(a); q = []
    while len(a) >= len(b):
        c = a[0]; q.append(c)
        for j in range(len(b)): a[j] -= c * b[j]
        a.pop(0)
    assert all(x == 0 for x in a), "not divisible"
    return q


def touched(T, chi, I, V):
    out = {}
    for k, m in I.items():
        f = reduce(pmul, [cyc(k)] * m, [1])
        h = pdiv(chi, f)
        nz = np.zeros(V.shape[1], dtype=bool)
        for p in PR:
            Tp = T % p; W = np.zeros_like(V)
            for c in h:
                W = (Tp @ W + (c % p) * V) % p
            nz |= (W != 0).any(axis=0)
        out[k] = nz
    return out


def v2(x):
    return (x & -x).bit_length() - 1


def classify(n, rels, ks, roots, plantD=False):
    res = K.analyse(n, rels, ks, roots)
    if res is None: return None
    I, M = res['I'], res['M']
    if not res['semis'] and not any(r[1] for r in res['rows']): return None
    rows = [r for r in res['rows'] if r[1]]
    if not rows: return None
    C = K.cartan(n, rels); T = K.coxeter_T(C)
    chi = [int(c) for c in res['chi']]
    V = np.zeros((n, len(rows)), dtype=np.int64)
    for j, r in enumerate(rows): V[r[0][0]:r[0][1] + 1, j] = 1
    tch = touched(T, chi, I, V)
    shared = {k for k in I if sum(1 for m in M if m % k == 0) >= 2}
    fam_of = {k: max(m for m in M if m % k == 0) for k in I}
    out = []
    for j, r in enumerate(rows):
        Tx = sorted(k for k in I if tch[k][j])
        p0, eps = r[1]
        L = reduce(K.lcm, Tx, 1)
        D = (p0 == max(M) or max(M) % p0 == 0) if plantD else any(m % p0 == 0 for m in M)
        Sw = any(m % L == 0 for m in M)
        Spc = len({fam_of[k] for k in Tx}) == 1
        so = len(M) >= 2 and all(k in shared for k in Tx)
        exc = eps < 0 and any(m % (L // 2) == 0 and v2(m) == v2(L) - 1 for m in M) and not Sw
        out.append(dict(u=r[0], p0=p0, eps=eps, T=Tx, L=L, D=D, Sw=Sw, Spc=Spc, so=so, exc=exc))
    # Euler form chi(X, Y) = [X]^T C^{-1} [Y] between D-labelled returners of DIFFERENT families (label = the unique
    # maximal index p0 divides; rows whose p0 divides two are left out).  Prediction (two orthogonal axes): 0.
    Ci = np.rint(np.linalg.inv(C.astype(float))).astype(np.int64)
    G = V.T @ Ci @ V
    lab = [[m for m in M if m % r['p0'] == 0] for r in out]
    xp = xn = xc = cp = cn = 0
    for i in range(len(out)):
        for j in range(len(out)):
            if len(lab[i]) == 1 and len(lab[j]) == 1 and lab[i] != lab[j]:
                xp += 1; xn += int(G[i, j] != 0)
                xc += int(bool(set(out[i]['T']) & set(out[j]['T'])))   # pairs touching a common piece: the only
                                                                         # pairs where 0 is not automatic
            elif len(lab[i]) == 1 and not out[j]['D'] and set(out[i]['T']) & set(out[j]['T']):
                cp += 1; cn += int(G[i, j] != 0)                         # control: returner vs non-returner
    return dict(I=I, M=M, shared=sorted(shared), rows=out, xp=xp, xn=xn, xc=xc, cp=cp, cn=cn)


def run(n, relsets, label, show=5, plantD=False):
    ks = K.cyclo_ks(n); roots = {k: np.exp(2j * np.pi / k) for k in ks}
    t0 = time.time()
    c = dict(alg=0, multiM=0, unis=0, D_ne_Sw=0, exc=0, D_ne_Spc=0, sharedonly=0, alg_DneSpc=0, alg_so=0,
             LnotTrue=0, epsPair=0)
    xtypes = {}   # chi type (I) of Phi_1-free algebras with cross pairs sharing a piece -> [algebras, ordered pairs, nonzero]
    ex = {'D_ne_Sw': [], 'D_ne_Spc': [], 'so': []}
    for rels in relsets:
        c['alg'] += 1
        res = classify(n, list(rels), ks, roots, plantD)
        if res is None: continue
        if len(res['M']) >= 2: c['multiM'] += 1
        rel = K.fmt_rel(n, rels)
        a1 = a2 = False
        for r in res['rows']:
            c['unis'] += 1
            # sanity: the true period of v is L (semisimple pieces), and p0 = L or L/2
            if not (r['p0'] == r['L'] or 2 * r['p0'] == r['L']): c['LnotTrue'] += 1
            # the pairing the lemma uses: eps = +1 with p0 = L, eps = -1 with p0 = L/2
            if not ((r['eps'] > 0 and r['p0'] == r['L']) or (r['eps'] < 0 and 2 * r['p0'] == r['L'])): c['epsPair'] += 1
            if r['D'] != r['Sw']:
                c['D_ne_Sw'] += 1; ex['D_ne_Sw'].append((rel, res['I'], r))
            if r['exc']: c['exc'] += 1
            if r['D'] != r['Spc']:
                c['D_ne_Spc'] += 1; a1 = True
                if len(ex['D_ne_Spc']) < 50: ex['D_ne_Spc'].append((rel, res['I'], r))
            if r['so']:
                c['sharedonly'] += 1; a2 = True
                if len(ex['so']) < 200: ex['so'].append((rel, res['I'], r))
        c['alg_DneSpc'] += a1; c['alg_so'] += a2
        ph1 = '_phi1' if 1 in res['I'] else ''
        c['xpairs' + ph1] = c.get('xpairs' + ph1, 0) + res['xp']; c['xnonzero' + ph1] = c.get('xnonzero' + ph1, 0) + res['xn']
        if res['xp']: c['alg_x' + ph1] = c.get('alg_x' + ph1, 0) + 1
        for kk in ('xc', 'cp', 'cn'): c[kk + ph1] = c.get(kk + ph1, 0) + res[kk]
        if res['xc']: c['alg_xc' + ph1] = c.get('alg_xc' + ph1, 0) + 1
        if res['xc'] and not ph1:
            t = xtypes.setdefault(str(sorted(res['I'].items())), [0, 0, 0])
            t[0] += 1; t[1] += res['xc']; t[2] += res['xn']
        if res['xn'] and len(ex.setdefault('xn' + ph1, [])) < 20: ex['xn' + ph1].append((rel, res['I'], None))
    print("%s n=%d: %s  (%.1f s)" % (label, n, c, time.time() - t0), flush=True)
    for t, v in sorted(xtypes.items()):
        print("   xtype %s: algs %d, cross pairs sharing a piece %d, chi!=0 (all cross pairs) %d" % (t, *v))
    for key, L in ex.items():
        for (rel, I, r) in L[:show]:
            if r is None: print("   %-9s %s I=%s" % (key, rel, I)); continue
            print("   %-9s %s I=%s U%d-%d p0=%d eps=%+d T=%s D=%d Sw=%d Spc=%d" % (
                key, rel, I, r['u'][0] + 1, r['u'][1] + 1, r['p0'], r['eps'], r['T'], r['D'], r['Sw'], r['Spc']))
    return c, ex


if __name__ == '__main__':
    a = sys.argv[1:]
    show = int(a[a.index('--show') + 1]) if '--show' in a else 5
    plantD = '--plantD' in a
    if a[0] == 'one':
        rel = a[1]; n = len(rel) + 2
        run(n, [K.rels_from_string(rel)], rel, show=1000, plantD=plantD)
    elif a[0] == 'all':
        n = int(a[1]); R = K.kupisch(n)
        if '--plan' in a:
            t0 = time.time(); run(n, R[:1000], 'plan', 0)
            print("LNAs %d, est. full %.0f s" % (len(R), (time.time() - t0) / 1000 * len(R))); sys.exit()
        if '--shard' in a:   # --shard LO HI: algebras R[LO:HI] only
            i = a.index('--shard'); lo, hi = int(a[i + 1]), min(int(a[i + 2]), len(R))
            run(n, R[lo:hi], 'all[%d:%d]' % (lo, hi), show, plantD)
        else:
            run(n, R, 'all', show, plantD)
    elif a[0] == 'rad':
        for n in range(int(a[1]), int(a[2]) + 1):
            run(n, [[(s, s + r) for s in range(n - r)] for r in range(2, n)], 'rad', show, plantD)
