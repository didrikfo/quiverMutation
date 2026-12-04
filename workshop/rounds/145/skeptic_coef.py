"""Skeptic, round 145: dimension-preserving engine plants on the own End(T) (the case PERR did not test).
COEF: in one slot (x, y) of OwnCat, replace the spanning set of e_x I e_y by a different subspace of the SAME rank
(one spanning vector v with >= 2 terms gets one coefficient multiplied by 2, or swaps its support path coefficient sign);
every Hom dimension unchanged, multiplication table changed.  Truth: generally a different (or inconsistent) category.
Report whether iso(OwnEndT_planted, true child) says NO, and at what stage; whether the planted table is associative
(assoc = number of failing basis triples); whether it equals the unplanted table; control: unplanted tables' associativity.
usage: timeout 10m .venv/bin/python -W ignore workshop/rounds/145/skeptic_coef.py   (3 s) -> skeptic_coef.out"""
import sys, collections
sys.path.insert(0, 'workshop/rounds/145')
import toolsmith_ownendt as T
from toolsmith_ownendt import H, E, R143, OwnEndT, OwnCat
from fractions import Fraction
from quivermutation import procedure

def rank(vs): return H.rank(vs)

class CoefCat(OwnCat):
    def __init__(s, A, slot, vi, mode):
        OwnCat.__init__(s, A); s.slot = slot; s.vi = vi; s.mode = mode
        v = dict(s.O.I[slot][vi]); ks = sorted(v, key=repr)
        if mode == 'x2': v[ks[0]] = v[ks[0]] * 2
        else: v[ks[0]] = -v[ks[0]]
        s.O.I = collections.defaultdict(list, {kk: list(vv) for kk, vv in s.O.I.items()}); s.O.I[slot][vi] = v

class CoefEndT(OwnEndT):
    def __init__(s, A, k, slot, vi, mode):
        s.C = CoefCat(A, slot, vi, mode); s.k = k; s.T = T.T_plus_own(A, k)
        s.lab = [k if nm == 'Y' else nm for nm, _ in s.T]; s.idx = {l: n for n, l in enumerate(s.lab)}
        s.V = {}; s.basis = {}; s.B = {}
        for X in range(len(s.T)):
            for Yy in range(len(s.T)): s._hom(X, Yy)

import itertools
def assoc(Et):
    n = len(Et.T); M = Et.M; bad = 0
    for X, Y, Z, W in itertools.product(range(n), repeat=4):
        dXY, dYZ, dZW = len(Et.basis[(X, Y)]), len(Et.basis[(Y, Z)]), len(Et.basis[(Z, W)])
        if not (dXY and dYZ and dZW): continue
        dXZ, dYW, dXW = len(Et.basis[(X, Z)]), len(Et.basis[(Y, W)]), len(Et.basis[(X, W)])
        for a in range(dXY):
            for b in range(dYZ):
                for c in range(dZW):
                    l = [sum(M[(X, Y, Z)][a][b][i] * M[(X, Z, W)][i][c][o] for i in range(dXZ)) for o in range(dXW)]
                    r = [sum(M[(Y, Z, W)][b][c][j] * M[(X, Y, W)][a][j][o] for j in range(dYW)) for o in range(dXW)]
                    if l != r: bad += 1
    return bad
AS = collections.Counter()
C = collections.Counter(); N = 0
for w in ('b', 'a'):
    for d, mv, A, k, ch in R143.steps(w):
        nodes, arrows, rels = E.child_data(ch)
        nbin = sum(1 for r in procedure.relationsFrom(A) if sum(1 for c in r.values() if c) > 1)
        O = H.Own(A); tried = 0; res = []
        for slot in sorted(O.I, key=repr):
            if slot[0] == slot[1]: continue
            for vi, v in enumerate(O.I[slot]):
                if sum(1 for c in v.values() if c) < 2: continue
                for mode in ('x2', 'neg'):
                    Ct = CoefCat(A, slot, vi, mode)
                    if rank(Ct.O.I[slot]) != rank(O.I[slot]): continue
                    # same subspace?  then not a plant
                    if rank(Ct.O.I[slot] + O.I[slot]) == rank(O.I[slot]): continue
                    try:
                        with T.nolib():
                            Et = CoefEndT(A, k, slot, vi, mode).table().rad(); v_ = E.iso(Et, nodes, arrows, rels, 60)
                        nb = assoc(Et); same = (Et.M == OwnEndT(A, k).table().rad().M and Et.basis == OwnEndT(A, k).table().rad().basis); AS[('sameTable', v_.split(':')[0], same, nb == 0)] += 1; AS[(v_.split(':')[0], 'assoc' if nb == 0 else 'NONASSOC')] += 1; v_ += ' nonassoc=%d' % nb
                    except AssertionError as e: v_ = 'NO:assert'
                    except Exception as e: v_ = 'ERR:' + type(e).__name__
                    res.append((slot, mode, v_)); C[v_.split(':')[0] + ':' + (v_.split(':')[1] if ':' in v_ else '')] += 1
                    tried += 1
                    break
                if tried >= 6: break
            if tried >= 6: break
        E0 = OwnEndT(A, k).table().rad(); AS[('control', assoc(E0))] += 1
        print('%s%d %s k=%d binomial rels=%d plants=%d' % (w, d, mv, k, nbin, tried), res, flush=True)
print('COEF tally', dict(C)); print('ASSOC tally', dict(AS))
