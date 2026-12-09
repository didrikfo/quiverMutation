"""Skeptic, round 149: second implementation of round-146 cohom()/torsion() (E-371), different inputs and code.
Inputs: the CHILD presentation (library child, the object under test) read with skeptic_lines.Alg (own Fraction
linear algebra on all u r w; no EndT table, no Et.M).  Support S = triples (x, y, z) distinct with
rad(x,y) rad(y,z) != 0 in e_x B e_z; 4-chains = (x, y, z, w) distinct with rad rad rad != 0.  Coboundary
d: C^2 (pairs) -> C^3 (S), d psi(xyz) = psi(xy) + psi(yz) - psi(xz); cocycle condition on 4-chains
phi(xyz) + phi(xzw) - phi(yzw) - phi(xyw) = 0.  dimZ, dimB by rank over Q; Smith factors of the 4-chain matrix by
an own integer elimination (gcd pivoting), not sympy.  Prints the round-146 numbers beside the new ones.
usage: timeout 10m .venv/bin/python -W ignore workshop/rounds/149/skeptic_cohom2.py > skeptic_cohom2.out"""
import sys, itertools, ast
from fractions import Fraction
sys.path.insert(0, 'workshop/rounds/145'); sys.path.insert(0, 'workshop/rounds/149')
from skeptic_lines import Alg, rank

def smith(M):
    """nonzero invariant factors of an integer matrix, own elimination."""
    A = [row[:] for row in M]; out = []
    while A and A[0]:
        nz = [(abs(A[i][j]), i, j) for i in range(len(A)) for j in range(len(A[0])) if A[i][j]]
        if not nz: break
        _, i, j = min(nz)
        A[0], A[i] = A[i], A[0]
        for r in A: r[0], r[j] = r[j], r[0]
        while True:
            p = A[0][0]; done = True
            for i in range(1, len(A)):
                q = A[i][0] // p
                if q: A[i] = [a - q * b for a, b in zip(A[i], A[0])]
                if A[i][0]: done = False
            for j in range(1, len(A[0])):
                q = A[0][j] // p
                if q:
                    for r in A: r[j] -= q * r[0]
                if A[0][j]: done = False
            if done:
                bad = [(i, j) for i in range(1, len(A)) for j in range(1, len(A[0])) if A[i][j] % p]
                if not bad: break
                i, j = bad[0]; A[0] = [a + b for a, b in zip(A[0], A[i])]; continue
            nz = [(abs(A[i][0]), i, 0) for i in range(len(A)) if A[i][0]] + [(abs(A[0][j]), 0, j) for j in range(len(A[0])) if A[0][j]]
            _, i, j = min(nz)
            if i: A[0], A[i] = A[i], A[0]
            if j:
                for r in A: r[0], r[j] = r[j], r[0]
        out.append(abs(A[0][0])); A = [r[1:] for r in A[1:]]
    return out

def nonzero_through(A, seq):
    x, w = seq[0], seq[-1]; B = A.P[(x, w)]
    if not B: return False
    ix = {p: i for i, p in enumerate(B)}; prods = []
    pieces = [A.P[(a, b)] for a, b in zip(seq, seq[1:])]
    if not all(pieces): return False
    for combo in itertools.product(*pieces):
        p = sum(combo, ()); v = [Fraction(0)] * len(B); v[ix[p]] = Fraction(1); prods.append(v)
    r0 = rank(A.I[(x, w)]) if A.I[(x, w)] else 0
    return rank(A.I[(x, w)] + prods) > r0

def run(nodes, arrows, rels):
    A = Alg(nodes, arrows, rels)
    S = [t for t in itertools.permutations(nodes, 3) if nonzero_through(A, t)]
    Sset = set(S); ix = {t: i for i, t in enumerate(S)}
    C4 = [q for q in itertools.permutations(nodes, 4) if q[:3] in Sset and (q[0], q[2], q[3]) in Sset and nonzero_through(A, q)]
    rows = []
    for x, y, z, w in C4:
        r = [0] * len(S)
        for t, s in (((x, y, z), 1), ((x, z, w), 1), ((y, z, w), -1), ((x, y, w), -1)): r[ix[t]] += s
        rows.append(r)
    rk4 = rank([[Fraction(c) for c in r] for r in rows]) if rows else 0
    dimZ = len(S) - rk4
    pairs = sorted({p for x, y, z in S for p in ((x, y), (y, z), (x, z))})
    Bm = [[Fraction((t[:2] == p) + (t[1:] == p) - ((t[0], t[2]) == p)) for t in S] for p in pairs]
    dimB = rank(Bm) if Bm else 0
    sm = sorted(set(smith(rows))) if rows else []
    return dict(support=len(S), chains4=len(C4), dimZ=dimZ, dimB=dimB, dimH_Q=dimZ - dimB, smith=sm)

if __name__ == '__main__':
    from toolsmith_ownendt import E, R143
    old = {}
    for line in open('workshop/rounds/146/skeptic_twist.out'):
        if line.startswith('{'):
            d = ast.literal_eval(line); old[d['step'].split()[0]] = d
    agree = 0
    for w in ('b', 'a'):
        for d, mv, Apar, k, ch in R143.steps(w):
            tag = '%s%d' % (w, d); nodes, arrows, rels = E.child_data(ch)
            new = run(nodes, arrows, rels); o = old[tag]
            same = all(new[key] == o[key] for key in new)
            agree += same
            print(tag, mv, 'NEW', new, '| r146', {key: o[key] for key in new}, '| agree' if same else '| DIFFER', flush=True)
    print('rows agreeing with round 146: %d of 16' % agree)
    # control: a matrix with known torsion (Smith 1, 2, 6) and the octahedral poset cocycle complex is in r146
    # positive control: incidence algebra of x1,x2 < y1,y2 < z1,z2 (order complex = octahedron = S^2): expect dimH_Q 1
    X, Y, Z = (1, 2), (3, 4), (5, 6)
    arr = [(x, y, 0) for x in X for y in Y] + [(y, z, 0) for y in Y for z in Z]
    rel = [{((x, 3, 0), (3, z, 0)): 1, ((x, 4, 0), (4, z, 0)): -1} for x in X for z in Z]
    print('octahedron control ->', run([1, 2, 3, 4, 5, 6], arr, rel), '(expect dimH_Q 1)')
    print('smith control [[2,4,4],[-6,6,12],[10,-4,-16]] ->', smith([[2, 4, 4], [-6, 6, 12], [10, -4, -16]]), '(expect [2, 6, 12])')
