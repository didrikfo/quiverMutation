"""Round 145 (toolsmith), referee items 1-2: the skeptic's COEF plants (workshop/rounds/145/skeptic_coef.py, same plant
family, same order, same cap of 6 per step) re-run against `iso_checked` (iso + associativity of the End(T) table).
COEF: in one slot (x, y) of OwnCat, one spanning vector of e_x I e_y with >= 2 terms gets its first coefficient (sorted by
repr) doubled; plants whose span is unchanged or whose rank changes are skipped (as the skeptic did).
Per plant: verdict before (iso only) and after (iso_checked); failing triples; whether the table equals the unplanted one.
For a plant that stays ISO with an associative table that differs from the unplanted one, a witness is searched:
a diagonal rescaling lambda (checked by substitution in every equation; printed as Hom(T_x,T_y)#basis index -> lambda, others 1) of the End(T) basis with lambda_c M0[a][b][c] = lambda_a lambda_b M'[a][b][c] for all a, b, c
(solved exactly: idempotents 1, the other basis vectors as sympy symbols, binomial system).
usage: timeout 10m .venv/bin/python -W ignore workshop/rounds/145/toolsmith_coefassoc.py   (~5 s) -> toolsmith_coefassoc.out"""
import sys, collections
sys.path.insert(0, 'workshop/rounds/145')
import sympy as sp
import toolsmith_ownendt as T
from toolsmith_ownendt import H, E, R143, OwnEndT, OwnCat, assoc, iso_checked
from quivermutation import procedure

class CoefCat(OwnCat):            # = skeptic_coef.CoefCat, mode 'x2' only (the skeptic's loop breaks after 'x2' on every slot)
    def __init__(s, A, slot, vi):
        OwnCat.__init__(s, A)
        v = dict(s.O.I[slot][vi]); ks = sorted(v, key=repr); v[ks[0]] = v[ks[0]] * 2
        s.O.I = collections.defaultdict(list, {kk: list(vv) for kk, vv in s.O.I.items()}); s.O.I[slot][vi] = v

class CoefEndT(OwnEndT):
    def __init__(s, A, k, slot, vi):
        s.C = CoefCat(A, slot, vi); s.k = k; s.T = T.T_plus_own(A, k)
        s.lab = [k if nm == 'Y' else nm for nm, _ in s.T]; s.idx = {l: n for n, l in enumerate(s.lab)}
        s.V = {}; s.basis = {}; s.B = {}
        for X in range(len(s.T)):
            for Yy in range(len(s.T)): s._hom(X, Yy)

def rescaling(E0, E1):
    """diagonal lambda with phi(e) = lambda_e e an algebra map E0 -> E1; returns dict or None (no such diagonal map)."""
    n = len(E0.T); lam = {}; eqs = []
    for X in range(n):
        for Y in range(n):
            for a in range(len(E0.basis[(X, Y)])):
                lam[(X, Y, a)] = sp.Integer(1) if X == Y and a == 0 and len(E0.basis[(X, Y)]) == 1 else sp.Symbol('l_%d_%d_%d' % (X, Y, a))
    for (X, Y, Z), M0 in E0.M.items():
        M1 = E1.M[(X, Y, Z)]
        for a in range(len(M0)):
            for b in range(len(M0[a])):
                for c in range(len(M0[a][b])):
                    e = lam[(X, Z, c)] * sp.Rational(M0[a][b][c].numerator, M0[a][b][c].denominator) \
                        - lam[(X, Y, a)] * lam[(Y, Z, b)] * sp.Rational(M1[a][b][c].numerator, M1[a][b][c].denominator)
                    e = sp.expand(e)
                    if e != 0: eqs.append(e)
    syms = sorted(set().union(*[e.free_symbols for e in eqs]), key=str) if eqs else []
    if not eqs: return {}
    sols = sp.solve(eqs, syms, dict=True)
    for so in sols:   # need every lambda nonzero; free symbols set to 1
        vals = {s_: sp.sympify(so.get(s_, s_)).subs({f: 1 for f in syms}) for s_ in syms}
        if all(v != 0 for v in vals.values()) and all(sp.expand(e.subs(vals)) == 0 for e in eqs):   # verified on every equation
            lab = E0.lab; out = {}
            for k_, v in vals.items():
                if v == 1: continue
                _, X, Y, a = str(k_).split('_'); out['Hom(T%s,T%s)#%s' % (lab[int(X)], lab[int(Y)], a)] = v
            return out
    return None

C = collections.Counter(); ROWS = []
for w in ('b', 'a'):
    for d, mv, A, k, ch in R143.steps(w):
        nodes, arrows, rels = E.child_data(ch)
        O = H.Own(A); tried = 0; res = []
        E0 = OwnEndT(A, k).table().rad()
        for slot in sorted(O.I, key=repr):
            if slot[0] == slot[1]: continue
            for vi, v in enumerate(O.I[slot]):
                if sum(1 for c in v.values() if c) < 2: continue
                Ct = CoefCat(A, slot, vi)
                if H.rank(Ct.O.I[slot]) != H.rank(O.I[slot]): continue
                if H.rank(Ct.O.I[slot] + O.I[slot]) == H.rank(O.I[slot]): continue
                try:
                    with T.nolib():
                        Et = CoefEndT(A, k, slot, vi).table().rad(); before = E.iso(Et, nodes, arrows, rels, 60)
                        after = iso_checked(Et, nodes, arrows, rels, 60)
                    nb = assoc(Et); same = (Et.M == E0.M and Et.basis == E0.basis)
                except AssertionError: before = after = 'NO:assert'; nb = None; same = None
                if after == 'NO:assert': cls = 'NO:assert'
                elif same: cls = 'no-op (table identical)'
                elif nb: cls = 'non-associative, ' + ('NO:assoc' if after.startswith('NO:assoc') else after.split(':')[0] + ' (' + after + ')')
                elif after == 'ISO': cls = 'associative changed, ISO'
                else: cls = 'associative changed, ' + after
                wit = ''
                if cls == 'associative changed, ISO':
                    r = rescaling(E0, Et); wit = 'rescaling ' + (repr(r) if r is not None else 'NONE (no diagonal one)')
                C[cls] += 1
                res.append('%s->%s before=%s after=%s nonassoc=%s %s' % (slot[0], slot[1], before, after, nb, wit))
                tried += 1
                break
            if tried >= 6: break
        print('%s%d %s k=%d plants=%d' % (w, d, mv, k, tried), flush=True)
        for r_ in res: print('   ', r_, flush=True)
print('COEF classes:', dict(C)); print('total plants', sum(C.values()))
