"""Round 165 skeptic: non-author audit of the nine strings of F-061.  Shares no code with rounds 135, 145-163 except the comparison
of returns (rounds/159/skeptic_nu3.py, mine).
1. strings: read out of theorist_all.sh and theorist_sk.py (what E-410 really ran), not retyped.
2. N_n(r): the relations are compared with "every path with r arrows is 0" built from n and r.
3. type: for the Fuchsian types of the record, the Coxeter polynomial is compared with the one of the extended canonical algebra <a,b,c],
   built here from its quiver (canonical algebra (a,b,c), one-point extension by a projective), chi(E) from its Euler form.
4. fingerprint of the record: n, cyclotomic indices, number of uniserials, uniserials returning; counted on all 1-digit neighbours too.
Usage (repo root): timeout 10m .venv/bin/python workshop/rounds/165/skeptic_audit.py"""
import os, re, sys
from itertools import product
import sympy as sp
H = os.path.dirname(os.path.abspath(__file__)); x = sp.Symbol('x')
sys.path.insert(0, os.path.join(H, '../159')); import skeptic_nu3 as nu3
R3 = os.path.join(H, '../163/')
used = {l.split()[0] for l in open(R3 + 'theorist_all.sh') if re.match(r'\d{9,} \d', l)}
used2 = set(re.findall(r'\("(\d{9,})"', open(R3 + 'theorist_sk.py').read().split('L=[')[1].split(']')[0])) - {'88888888000000'}
# record: name -> (string, cyclotomic indices, uniserials, {(p, q): number returning}, some returning uniserials, type)
REC = {
 'N_14(5)': ('555555555000', None, 60, {(5, 6): 2, (12, 14): 17}, {(2, 2): (5, 6), (13, 13): (5, 6)}, (2, 6, 6)),
 'N_15(3)': ('3333333333330', None, 42, {(8, 9): 8, (9, 10): 2}, {}, (2, 3, 10)),
 'N_15(8)': ('8888888000000', None, 92, {(9, 10): 11, (8, 9): 5}, {}, (2, 3, 10)),
 'N_14(7)': ('777777700000', (2, 2, 14, 18), 77, {(7, 8): 4, (9, 10): 11}, {}, None),
 'N_16(7)': ('77777777700000', (2, 2, 3, 6, 12, 14), 91, {(12, 14): 17, (7, 8): 4}, {(3, 3): (7, 8), (6, 6): (7, 8), (11, 11): (7, 8), (14, 14): (7, 8), (5, 9): (12, 14), (8, 9): (12, 14), (8, 12): (12, 14)}, None),
 'N_17(6)': ('666666666660000', (2, 8, 9, 18), 87, {(4, 5): 4, (18, 22): 14}, {}, None),
 '0033440400': ('0033440400', (2, 2, 10, 18), 42, {(5, 6): 1, (9, 10): 4}, {(2, 4): (5, 6), (5, 7): (9, 10), (7, 11): (9, 10), (11, 12): (9, 10), (8, 10): (9, 10)}, None),
 '00334403330': ('00334403330', (2, 2, 2, 10, 14), 42, {(5, 6): 1, (7, 8): 4}, {(2, 4): (5, 6), (5, 7): (7, 8)}, None),
 '0044055000': ('0044055000', (2, 2, 10, 18), 50, {(5, 6): 3, (9, 10): 2}, {(2, 4): (9, 10), (6, 9): (9, 10), (1, 5): (5, 6), (5, 10): (5, 6), (10, 12): (5, 6)}, None)}
def rels(d):                                                     # GLOSSARY "Relation-length row": entry i = arrows of the relation starting at i
    return [(i, i + int(c)) for i, c in enumerate(d, 1) if c != '0']
def paths(n, rel): return {(a, b) for a in range(1, n + 1) for b in range(a, n + 1) if not any(a <= s and t <= b for s, t in rel)}
def cox(C):                                                      # C unipotent up to order; Phi = -C^-T C
    return sp.Matrix(-(C.inv().T) * C).charpoly(x).as_expr()
def cart(n, P): return sp.Matrix(n, n, lambda i, j: int((i + 1, j + 1) in P))
def indices(e):
    out = []
    for h, m in sp.factor_list(e, x)[1]:
        k = next((k for k in range(1, 200) if sp.expand(sp.cyclotomic_poly(k, x) - h) == 0), None); out += [k] * m
    return tuple(sorted(out, key=str if None in out else int))
def extcan(p):
    """<p1,p2,p3]: vertices 0, arms, w (canonical algebra: 3 arms from 0 to w, one relation), plus * extended by P_0 at the source side.
    dim Hom(P_u, P_v) as the Cartan matrix: arms are linear, dim e_0 C e_w = 3 - 1 = 2; * -> 0 without relations"""
    V = ['*', 0] + [(a, i) for a in range(3) for i in range(1, p[a])] + ['w']
    def d(u, v):
        if u == v: return 1
        if u == '*': return d(0, v) if v != '*' else 1
        if v == '*' or u == 'w' or v == 0: return 0
        if u == 0: return 2 if v == 'w' else 1
        if v == 'w': return 1
        return int(u[0] == v[0] and u[1] < v[1])
    return sp.Matrix(len(V), len(V), lambda i, j: d(V[i], V[j]))
def returns(d, depth):
    alg = nu3.Alg(d); assert not nu3.builtin(alg); o = {}
    for _, a, b in nu3.objects(alg, 'U'):
        r = nu3.first_return(alg, a, b, depth, 4000)[0]
        if r: o[a, b] = r
    return o
def cnt(o):
    c = {}
    for r in o.values(): c[r] = c.get(r, 0) + 1
    return c
if __name__ == '__main__':
    print('strings run by E-410 = strings of the record:', used == used2 == {v[0] for v in REC.values()})
    for p, n in (((2, 3, 7), 12), ((2, 3, 11), 16)): assert extcan(p).shape[0] == n
    print('type control: <2,3,11] against N_16(8):', cox(extcan((2, 3, 11))) == cox(cart(16, paths(16, [(i, i + 8) for i in range(1, 9)]))), '; against N_16(7):', cox(extcan((2, 3, 11))) == cox(cart(16, paths(16, [(i, i + 7) for i in range(1, 10)]))))
    for name, (d, idx, nu, cn, some, ty) in REC.items():
        n = len(d) + 2; P = paths(n, rels(d)); e = cox(cart(n, P)); line = []
        m = re.fullmatch(r'N_(\d+)\((\d+)\)', name)
        if m:
            N, r = int(m[1]), int(m[2]); line.append(f"relations = all {r}-arrow paths on {N} vertices: {n == N and set(rels(d)) == {(i, i + r) for i in range(1, N - r + 1)}}")
        if ty: line.append(f"chi = chi<{ty[0]},{ty[1]},{ty[2]}]: {sp.expand(e - cox(extcan(ty))) == 0}")
        dep = 2 * max(p + q for p, q in cn); o = returns(d, dep)
        def same(d2, P2, o2=None):
            """how many of the recorded facts (chi, uniserials, returns) the string d2 meets, in this order"""
            if indices(cox(cart(n, P2))) != indices(e): return 0
            if len(P2) != nu: return 1
            o2 = returns(d2, dep) if o2 is None else o2
            return 3 if cnt(o2) == cn and all(o2.get(k) == v for k, v in some.items()) else 2
        line.append(f"indices {indices(e)}{'' if idx is None else ' = record: ' + str(indices(e) == idx)}; uniserials {len(P)} = {nu}: {len(P) == nu}; returns = record: {same(d, P, o) == 3}")
        seen = {frozenset(P)}; lv = {0: 0, 1: 0, 2: 0, 3: 0}; who = []
        for i, c in product(range(len(d)), '023456789'):
            if c != '0' and i + 1 + int(c) > n: continue
            d2 = d[:i] + c + d[i + 1:]; P2 = paths(n, rels(d2))
            if frozenset(P2) in seen: continue
            seen.add(frozenset(P2)); s = same(d2, P2); lv[s] += 1
            if s == 3: who.append(d2)
        print(f"{name:12} {d} n={n}: " + '; '.join(line) + f" | neighbours {sum(lv.values())}: wrong chi {lv[0]}, wrong number of uniserials {lv[1]}, wrong returns {lv[2]}, not caught {lv[3]} {who}", flush=True)
