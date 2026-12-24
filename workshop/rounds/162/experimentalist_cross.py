"""Round 162 experimentalist: every Coxeter key group that h splits (output of experimentalist_twhh.py merge), against
 (1) the Cartan level: signature of S = C + C^T, SNF(aC + C^T) for a = 1, +-2, +-3, -1, 4, 5, q_S (round 158's, nonsingular S);
 (2) YES truth: the move census orbits (freeMoves.derivedOrbits: every move a recorded derived equivalence) -- no orbit may
     hold two h-vectors.
usage: timeout 10m .venv/bin/python -W ignore workshop/rounds/162/experimentalist_cross.py N M FILE   (FILE = merge / sweep .out, first members read)"""
import sys, re, time, collections
sys.path.insert(0, '.'); sys.path.insert(0, 'workshop/rounds/162'); sys.path.insert(0, 'workshop/rounds/158')
import numpy as np, sympy as sp
from sympy.matrices.normalforms import smith_normal_form
import experimentalist_twhh as X, experimentalist_zcong as Z
from quivermutation import coxeterTables as ct, freeMoves

def cartan_level(r, N):
    C = np.array(ct.lnaCartanMatrix(N, r)); S = C + C.T; out = [Z.signature(S.tolist())]
    for a in (1, 2, -2, 3, -3, -1, 4, 5):
        D = smith_normal_form(sp.Matrix((a * C + C.T).tolist()), domain=sp.ZZ)
        out.append((a, tuple(sorted(abs(int(D[i, i])) for i in range(N) if abs(int(D[i, i])) != 1))))
    out.append(('q', Z.qS(S.tolist())) if round(abs(np.linalg.det(S))) not in (0,) else ('q', None))
    return tuple(out)

def main():
    N, M, f = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]; t = time.time()
    keys = ct.lnaKeys(N); G = collections.defaultdict(list)
    for r, k in keys.items(): G[k].append(tuple(r))
    first = re.findall(r"first (\d+)", open(f).read()) or re.findall(r"\(\d+, '(\d+)'\)", open(f).read())
    ks = list(dict.fromkeys(keys[tuple(map(int, w))] for w in first))
    orb = freeMoves.derivedOrbits(N, free=True, edges=True, doubles=True)[1]
    print(f"N={N} M={M} p={X.P}: {len(ks)} split groups; census {len(orb)} orbits {time.time() - t:.0f}s", flush=True)
    for k in ks:
        v = sorted(G[k]); H = {r: X.show(X.dims(X.LNA(r, N), M)) for r in v}
        cl = collections.defaultdict(list)
        for r in v: cl[H[r]].append(r)
        os_ = [o for o in map(lambda o: [tuple(r) for r in o], orb.values()) if o[0] in H]
        bad = sum(len({H.get(r) for r in o}) > 1 for o in os_)
        print(f"GROUP size {len(v)}: h-classes {sorted(map(len, cl.values()))}; {len(os_)} census orbits, {sum(len(o) for o in os_)} LNAs, orbits with two h: {bad} {time.time() - t:.0f}s")
        cache = {}
        lv = {h: collections.Counter(cache.setdefault(tuple(map(tuple, ct.lnaCartanMatrix(N, r))), None) or cartan_level(r, N) for r in (m if len(m) <= 60 else m[::len(m) // 40])) for h, m in cl.items()}
        a, b = [set(c) for c in lv.values()][:2]
        print('    Cartan-level profiles shared by the two h-classes:', len(a & b), '| profiles per class', len(a), len(b))
        for (h, m), c in zip(cl.items(), lv.values()):
            for pr, cnt in c.items():
                print('    ', X.dig(m[0]), 'class', len(m), '| sampled', cnt, '| sig', pr[0], 'SNF', {x[0]: x[1] for x in pr[1:-1] if x[1]}, 'q_S', str(pr[-1][1])[:110], flush=True)
main()
