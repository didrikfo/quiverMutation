"""Skeptic, round 146 (T5 / H-023): a Groebner-only plant for the E-368 test (child ~ End(T)^op, own engine).
TWIST: an engine error in composition that rescales every product Hom(T_X,T_Y) x Hom(T_Y,T_Z) -> Hom(T_X,T_Z) (X,Y,Z
distinct) by a scalar phi(X,Y,Z) (e.g. a sign/scalar convention bug for maps through particular objects).  Every Hom
dimension, every rank of every composition (so Cartan, irr, profile) is unchanged.  The table stays associative iff phi
is a 2-cocycle on the 4-chains with nonzero triple product; it is iso to the true table by a diagonal rescaling iff phi is
a coboundary (psi(XY) psi(YZ) / psi(XZ)).  We compute, in log coordinates (exponents over Q), the cocycle space Z and the
coboundary space B on the support (dimH_Q = dim Z/B) and the Smith invariant factors of the integer coboundary C^2 -> C^3
(all 1 <=> H_2 torsion-free); dimH_Q = 0 and smith = [1] <=> H_2(Z) = 0 <=> every k*-valued cocycle (k = closure of Q) is
a coboundary.  Plants run: COB = 2 random coboundary twists per row (truth-ISO); ZERO = one composition triple set to 0
(the engine skips a product), kept only when the table stays associative; verdict by E.iso, profile compared.
usage: timeout 10m .venv/bin/python -W ignore workshop/rounds/146/skeptic_twist.py [all|b|a] [tmax]  -> skeptic_twist.out"""
import sys, itertools, collections, time
sys.path.insert(0, 'workshop/rounds/145')
import toolsmith_ownendt as T
from toolsmith_ownendt import H, E, R143, OwnEndT
from fractions import Fraction

def nz(M): return any(any(any(c for c in v) for v in row) for row in M)

def support(Et):
    n = len(Et.T); S = []
    for X, Y, Z in itertools.permutations(range(n), 3):
        if nz(Et.M[(X, Y, Z)]): S.append((X, Y, Z))
    return S

def chains(Et, S):
    """4-chains (X,Y,Z,W) distinct with some (ab)c != 0."""
    n = len(Et.T); Sset = set(S); out = []
    for X, Y, Z, W in itertools.permutations(range(n), 4):
        if (X, Y, Z) not in Sset or (X, Z, W) not in Sset: continue
        M1, M2 = Et.M[(X, Y, Z)], Et.M[(X, Z, W)]
        dXZ = len(Et.basis[(X, Z)]); hit = False
        for a in range(len(M1)):
            for b in range(len(M1[a])):
                u = M1[a][b]
                if not any(u): continue
                for c in range(len(Et.basis[(Z, W)])):
                    if any(sum(u[i] * M2[i][c][o] for i in range(dXZ)) for o in range(len(Et.basis[(X, W)]))): hit = True; break
                if hit: break
            if hit: break
        if hit: out.append((X, Y, Z, W))
    return out

def cohom(Et):
    S = support(Et); ix = {t: i for i, t in enumerate(S)}; C4 = chains(Et, S)
    rows = []
    for X, Y, Z, W in C4:
        r = [Fraction(0)] * len(S)
        for t, s in (((X, Y, Z), 1), ((X, Z, W), 1), ((Y, Z, W), -1), ((X, Y, W), -1)): r[ix[t]] += s
        rows.append(r)
    Zs = E.nullspace(rows, len(S)) if rows else [[Fraction(int(i == j)) for i in range(len(S))] for j in range(len(S))]
    pairs = sorted({(X, Y) for X, Y, Z in S} | {(Y, Z) for X, Y, Z in S} | {(X, Z) for X, Y, Z in S})
    Bs = []
    for p in pairs:
        v = [Fraction(0)] * len(S)
        for (X, Y, Z), i in ix.items():
            if (X, Y) == p: v[i] += 1
            if (Y, Z) == p: v[i] += 1
            if (X, Z) == p: v[i] -= 1
        Bs.append(v)
    rB = len(E.rref(Bs, len(S))[0]) if Bs else 0
    reps = []; cur = E.rref(Bs, len(S))[0] if Bs else []
    for z in Zs:
        R2, _ = E.rref(cur + [z], len(S))
        if len(R2) > len(cur): reps.append(z); cur = R2
    return S, C4, len(Zs), rB, reps

def twisted(Et, S, v, base=2):
    """copy of Et with M(X,Y,Z) scaled by base^v[t] (v integer vector on support S), radical recomputed."""
    import copy
    Et2 = copy.copy(Et); Et2.M = dict(Et.M)
    for t, e in zip(S, v):
        f = Fraction(base) ** int(e)
        Et2.M[t] = [[[c * f for c in vec] for vec in row] for row in Et.M[t]]
    return Et2.rad()

def integral(z):
    from math import lcm
    L = 1
    for c in z: L = lcm(L, Fraction(c).denominator)
    return [int(c * L) for c in z]

def torsion(Et, S, C4):
    """nonzero Smith invariant factors of the coboundary C^2 -> C^3 (integer matrix); H_2(Z) torsion-free iff all are 1."""
    from sympy import Matrix, ZZ
    from sympy.matrices.normalforms import smith_normal_form
    if not C4: return []
    ix = {t: i for i, t in enumerate(S)}; rows = []
    for X, Y, Z, W in C4:
        r = [0] * len(S)
        for t, s_ in (((X, Y, Z), 1), ((X, Z, W), 1), ((Y, Z, W), -1), ((X, Y, W), -1)): r[ix[t]] += s_
        rows.append(r)
    D = smith_normal_form(Matrix(rows), domain=ZZ)
    return sorted({abs(D[i, i]) for i in range(min(D.shape)) if D[i, i] != 0})

def coboundary(S, rng):
    psi = collections.defaultdict(lambda: rng.randint(-2, 2))
    return [psi[(X, Y)] + psi[(Y, Z)] - psi[(X, Z)] for X, Y, Z in S]

def zero_plant(Et, t):
    import copy
    Et2 = copy.copy(Et); Et2.M = dict(Et.M)
    Et2.M[t] = [[[0 * c for c in vec] for vec in row] for row in Et.M[t]]
    return Et2.rad()

if __name__ == '__main__':
    import random
    mode = sys.argv[1] if len(sys.argv) > 1 else 'all'; tmax = int(sys.argv[2]) if len(sys.argv) > 2 else 90
    t00 = time.time(); TAL = collections.Counter(); ZT = collections.Counter(); rng = random.Random(146)
    for w in (('b', 'a') if mode == 'all' else (mode,)):
        for d, mv, A, k, ch in R143.steps(w):
            t0 = time.time(); nodes, arrows, rels = E.child_data(ch)
            with T.nolib(): Eo = OwnEndT(A, k).table().rad()
            J0 = H.own_verdict(A, k)['own_Hm1']
            schur = max(len(Eo.basis[(X, Z)]) for X in range(len(Eo.T)) for Z in range(len(Eo.T))) == 1
            S, C4, dZ, dB, reps = cohom(Eo); tor = torsion(Eo, S, C4)
            P0 = R143.profile_E(Eo)
            # TWIST controls: random coboundary twists (truth-ISO by construction), base 2
            cob = []
            for _ in range(2):
                v = coboundary(S, rng)
                with T.nolib():
                    Et = twisted(Eo, S, v); nb = T.assoc(Et); vv = E.iso(Et, nodes, arrows, rels, tmax)
                cob.append('%s/na%d/prof%s' % (vv, nb, R143.profile_E(Et) == P0)); TAL[('COB', vv, nb)] += 1
            # ZERO plants: one composition Hom(X,Y) x Hom(Y,Z) -> Hom(X,Z) set to 0 (engine skips a product)
            zs = []
            for t in S:
                with T.nolib():
                    Et = zero_plant(Eo, t); nb = T.assoc(Et)
                    if nb: ZT[('nonassoc',)] += 1; continue
                    vv = E.iso(Et, nodes, arrows, rels, tmax)
                pe = R143.profile_E(Et) == P0
                key = (vv.split('(')[0], 'profEQ' if pe else 'profNO'); ZT[key] += 1
                zs.append('%s->%s->%s %s %s' % (Eo.lab[t[0]], Eo.lab[t[1]], Eo.lab[t[2]], vv, key[1]))
            print(dict(step='%s%d %s' % (w, d, mv), k=k, J=J0, schurian=schur, support=len(S), chains4=len(C4), dimZ=dZ, dimB=dB,
                       dimH_Q=len(reps), smith=tor, cob=cob, zero_assoc=zs, t=round(time.time() - t0, 1)), flush=True)
    print('COB tally (kind, verdict, nonassoc) -> count', dict(TAL))
    print('ZERO tally (verdict, profile vs unplanted) -> count', dict(ZT)); print('time %.0f s' % (time.time() - t00))
