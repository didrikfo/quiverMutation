"""Round 165 skeptic: does Theorem C's certificate (E-410 / F-061) say NO where NO is true?
Certificate code: workshop/rounds/163/theorist_sk.py (second nu code), F_32003.  Truth of NO never comes from the certificate:
  third slope : a uniserial with a nu-return of a slope other than s1, s2 (rounds/159/skeptic_nu3.py, stable category) contradicts part 3
  growth      : dim H^*(nu^k S) not O(k) contradicts part 4;  K0          : F'F != 0 on K0 contradicts the existence of the maps
A NO of the certificate is about the f that was tried, so every NO is retried with --seeds other random f, g.
Usage (repo root): timeout 10m .venv/bin/python workshop/rounds/165/skeptic_no.py mis|k0no|nine [i/m]"""
import os, sys, random
H = os.path.dirname(os.path.abspath(__file__)); args = sys.argv[1:]; sys.argv = ['x', 'none']
exec(compile(open(os.path.join(H, '../163/skeptic_k0res.py')).read().rsplit('\n{', 1)[0], 'k0res', 'exec'))
for r in ('159', '163'): sys.path.insert(0, os.path.join(H, '..', r))
import skeptic_nu3 as nu3, theorist_sk as sk
import sympy as sp
SEEDS = 4
def cert(rel, f, g, back, seeds=SEEDS):
    """simples at which no certificate was found in `seeds` random tries; for each the reason: K = K0 forbids, T = terms differ, G = g not iso"""
    al = sk.A(rel); K0 = set(Lna(rel).killed(f, g)); bad = {}
    for i in range(1, al.n + 1):
        S = sk.simple(al, i); W = sk.shift(sk.pw(al, S, f[0]), -f[1])
        for s in range(seeds):
            rng = random.Random(1000 * s + i)
            C = sk.cone(al, S, W, sk.hom(al, S, W, rng)) if back else sk.cone(al, W, S, sk.hom(al, W, S, rng))
            if not C[0]: break
            Y = sk.shift(sk.pw(al, C, g[0]), -g[1])
            if sk.isiso(al, Y, C, rng): break
            t = lambda X: {k: sorted(v) for k, v in X[0].items()}
            why = 'T' if t(Y) != t(C) else 'G'
        else:
            bad[i] = 'K' if i not in K0 else why
    return al.n, bad
def fourways(rel, f, g):
    out = {}
    for lab, a, b in (('f1', f, g), ('f2', g, f)):
        for back in (False, True): out[lab + ('S->' if back else '->S')] = cert(rel, a, b, back)
    return out
def show(o):
    n = next(iter(o.values()))[0]
    return ' '.join(f"{k} {n - len(b)}/{n}" + (''.join(sorted(set(b.values()))) if b else '') for k, (_, b) in o.items())
def slopes(rel, depth):
    alg = nu3.Alg(rel); assert not nu3.builtin(alg); R = {}
    for _, a, b in nu3.objects(alg, 'U'):
        r = nu3.first_return(alg, a, b, depth, 4000)[0]
        if r: R.setdefault(r, []).append((a, b))
    return R
def growth(rel, ks=(20, 40, 80)):
    """max over simples of dim H^*(nu^k S), k in ks, from the minimal complexes of projectives"""
    al = sk.A(rel); m = {k: 0 for k in ks}
    for i in range(1, al.n + 1):
        X = sk.simple(al, i)
        for k in range(1, max(ks) + 1):
            X = sk.nu(al, X)
            if k in m: m[k] = max(m[k], sum(map(len, X[0].values())))
    return [m[k] for k in ks]
def passing():
    for name, (d, f, g) in SIX.items():
        seen = {tuple(Lna(d).U[1:])}
        for i, c in cart(range(len(d)), '023456789'):
            e = d[:i] + c + d[i + 1:]
            try: A = Lna(e)
            except ValueError: continue
            if tuple(A.U[1:]) in seen: continue
            seen.add(tuple(A.U[1:]))
            if len(A.killed(f, g)) == A.n: yield name, e, f, g
if __name__ == '__main__':
    mode = args[0]; sl = tuple(map(int, args[1].split('/'))) if len(args) > 1 else (0, 1)
    if mode == 'mis': jobs = list(passing())
    elif mode == 'nine':
        jobs = [(k, *v) for k, v in SIX.items()] + [('N_14(5)', '555555555000', (5, 6), (12, 14)), ('N_15(3)', '3333333333330', (16, 18), (18, 20)),
                ('N_15(8)', '8888888000000', (9, 10), (8, 9))]
    elif mode == 'k0no':
        jobs = [('777.. as N_17(6)', '777777777000000', (4, 5), (18, 22))]
    for j, (name, d, f, g) in enumerate(jobs):
        if j % sl[1] != sl[0]: continue
        o = fourways(d, f, g); best = any(not b for _, b in o.values()); s0 = {sp.Rational(f[1], f[0]), sp.Rational(g[1], g[0])}
        R = slopes(d, 2 * max(sum(f), sum(g))); third = {r: v for r, v in R.items() if sp.Rational(r[1], r[0]) not in s0}
        print(f"{name:12} {d} {f}x{g} | {'YES' if best else 'NO '} | {show(o)} | returns { {r: len(v) for r, v in R.items()} } | third slope {bool(third)} | terms at k=20,40,80 {growth(d)}", flush=True)
