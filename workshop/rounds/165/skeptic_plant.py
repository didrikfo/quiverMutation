"""Round 165 skeptic: NO controls for Theorem C's certificate that K0 cannot see, and the K0-NO algebras.
q2    at the six: replace q by q - 2 or q + 2 in one factor.  K0 sees only the parity of q, so all simples still pass on K0.
      Truth NO without the certificate: a uniserial with a recorded return (nu3, stable category) has the slope that was removed.
three sampled LNAs (seed fixed, Phi of finite order): how many slopes occur among uniserial returns; three would give a NO by part 3.
held  A,B,..: certificate at the given LNAs, pair = their own two uniserial returns, and with q + 2.
neigh the one-digit neighbours that K0 refuses (a check of the code: K0 already forces NO).
k0no  the five algebras of E-411 where no pair can work, four short pairs each, one try.
Usage (repo root): timeout 10m .venv/bin/python workshop/rounds/165/skeptic_plant.py q2 [i/m] | three N SAMPLE | held A,B,.. | neigh [i/m] | k0no [ALGEBRA]"""
import os, sys, random, time
H = os.path.dirname(os.path.abspath(__file__)); argv = sys.argv[1:]; sys.argv = ['x', 'none']
sys.path.insert(0, H)
from skeptic_no import *
mode = argv[0]
if mode == 'q2':
    a, m = map(int, argv[1].split('/')) if len(argv) > 1 else (0, 1); j = -1
    for name, (d, f, g) in SIX.items():
        for lab, F, G in (('q-2', (f[0], f[1] - 2), g), ('q+2', (f[0], f[1] + 2), g), ("q'-2", f, (g[0], g[1] - 2)), ("q'+2", f, (g[0], g[1] + 2))):
            j += 1
            if j % m != a: continue
            k = len(Lna(d).killed(F, G)); o = {}
            for l, A, B in (('f1', F, G), ('f2', G, F)):
                for back in (False, True): o[l + ('S->' if back else '->S')] = cert(d, A, B, back, 2)
            print(f"{name:12} {lab:5} {F}x{G}: K0 passes {k}/{Lna(d).n} | {'YES (WRONG)' if any(not b for _, b in o.values()) else 'NO'} | {show(o)}", flush=True)
elif mode == 'three':
    n, N = int(argv[1]), int(argv[2]); rng = random.Random(165); seen = set(); cnt = {}; t0 = time.time()
    while len(seen) < N and time.time() - t0 < 500:
        d = ''; 
        for i in range(1, n - 1):
            c = rng.choice([0, 2, 3, 4, 5, 6, 7]); d += str(c if i + c <= n else 0)
        A = Lna(d); u = tuple(A.U[1:])
        if u in seen: continue
        seen.add(u); E = [A.iv(i, i) for i in range(1, n + 1)]; W = E; fin = 0
        for k in range(1, 400):
            W = [A.nu(w) for w in W]
            if W == E or W == [[-c for c in e] for e in E]: fin = k; break
        if not fin: cnt['infinite order'] = cnt.get('infinite order', 0) + 1; continue
        alg = nu3.Alg(d); R = {}
        for _, a, b in nu3.objects(alg, 'U'):
            r = nu3.first_return(alg, a, b, 50, 150)[0]
            if r: R.setdefault(sp.Rational(r[1], r[0]), r)
        cnt[len(R)] = cnt.get(len(R), 0) + 1
        if len(R) >= 2: print(d, 'order', fin, 'returns', sorted(R.values()), flush=True)
    print('n', n, 'sampled', len(seen), 'number of slopes among uniserial returns:', cnt)
elif mode == 'held':
    # the two-slope LNAs met by `three 11 3000`: pair = the two uniserial returns; wrong pair = q + 2 in the first
    # prediction written before the run: YES at the recorded returns at every one, NO at every wrong pair
    for d in argv[1].split(','):
        R = sorted(slopes(d, 50)); f, g = R[0], R[-1]
        for lab, F in (('returns', f), ('q+2', (f[0], f[1] + 2))):
            print(d, lab, F, g, 'K0 passes', len(Lna(d).killed(F, g)), '|', show(fourways(d, F, g)), flush=True)
elif mode == 'neigh':
    # the one-digit neighbours that fail on K0: first and last simple K0 forbids, order and direction that certify the original, one try
    a, m = map(int, argv[1].split('/')) if len(argv) > 1 else (0, 1); j = -1; tot = yes = skip = 0; ok = set(e for _, e, _, _ in passing())
    for name, (d, f, g) in SIX.items():
        seen = {tuple(Lna(d).U[1:])}
        if name == 'N_17(6)': f, g = g, f
        for i, c in cart(range(len(d)), '023456789'):
            e = d[:i] + c + d[i + 1:]
            try: A = Lna(e)
            except ValueError: continue
            if tuple(A.U[1:]) in seen: continue
            seen.add(tuple(A.U[1:])); j += 1
            if e in ok or j % m != a: continue
            al = sk.A(e); K = [x for x in range(1, A.n + 1) if x not in A.killed(f, g)]
            for x in {K[0], K[-1]}:
                S = sk.simple(al, x); X = S; big = False; r = random.Random(x); back = name == 'N_16(7)'
                def pw(X, p):
                    for _ in range(p):
                        X = sk.nu(al, X)
                        if sum(map(len, X[0].values())) > 150: return None
                    return X
                X = pw(S, f[0])
                if X is None: skip += 1; continue
                W = sk.shift(X, -f[1]); C = sk.cone(al, S, W, sk.hom(al, S, W, r)) if back else sk.cone(al, W, S, sk.hom(al, W, S, r))
                Y = pw(C, g[0]) if C[0] else C
                if Y is None: skip += 1; continue
                tot += 1; good = not C[0] or sk.isiso(al, sk.shift(Y, -g[1]), C, r); yes += good
                if good: print('YES WHERE K0 FORBIDS', e, x)
    print(f'shard {a}/{m}: simples run {tot}, certified {yes}, skipped because an object exceeded 150 summands {skip}')
else:
    for d in ([argv[1]] if len(argv) > 1 else ['240033030', '303304000', '303304002', '304040030', '040033030']):
        t0 = time.time(); A = Lna(d)
        for f, g in (((2, 2), (3, 3)), ((2, 3), (3, 4)), ((3, 3), (4, 5)), ((4, 5), (2, 2))):
            for back in (False, True):
                n, b = cert(d, f, g, back, 1)
                print(f"{d} {f}x{g} {'S->' if back else '->S'}: K0 {len(A.killed(f, g))}/{n}, certificate {n - len(b)}/{n} ({time.time() - t0:.0f} s)", flush=True)
