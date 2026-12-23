"""Round 161 (theorist, answer to the referee): Theorem S fails in characteristic p if the relations come from the library.
Parent: a:1->2, x,y:2->3, z:3->4, I = (ax + ay, xz - yz), i = 1 (the referee's example).
For F_p (and Q = 'p = 0'): dim Hom(P_v, P_1^*) = dim {p in e_2 Lambda e_v : ap in I}, against the slot (1*, v) of the child
that `mutateAtVertex` returns (its kernel step works in Fraction), pre-Note.  Dimensions by plain rank over F_p of the spans
u.r.w (all quivers here are acyclic); no library algebra code except `mutateAtVertex` itself.
usage (repository root): .venv/bin/python -W ignore workshop/rounds/161/theorist_fp.py"""
import sys
from fractions import Fraction
sys.path[:0] = ['.', 'workshop/rounds/154']
import toolsmith_lemmah as L
from quivermutation import procedure as pr

def rank(rows, p):
    """Rank of a list of {column: coefficient}, over F_p, or over Q when p = 0."""
    piv = {}; f = (lambda c: Fraction(c)) if not p else (lambda c: int(c) % p)
    inv = (lambda c: 1 / c) if not p else (lambda c: pow(c, -1, p))
    for r in rows:
        r = {k: f(c) for k, c in r.items() if f(c)}
        while r:
            k = min(r)
            if k not in piv: u = inv(r[k]); piv[k] = {q: f(c * u) for q, c in r.items()}; break
            u = r[k]; r = {q: f(r.get(q, 0) - u * piv[k].get(q, 0)) for q in set(r) | set(piv[k])}
            r = {q: c for q, c in r.items() if c}
    return len(piv)

def paths(Q, x, y):
    out = [()] if x == y else []
    for a in Q.out_edges(x, keys=True): out += [(tuple(a),) + w for w in paths(Q, a[1], y)]
    return out

def span(Q, R, x, y):
    """Spanning set of e_x I e_y: all u.r.w."""
    out = []
    for r in R:
        s, t = next(iter(r))[0][0], next(iter(r))[-1][1]
        out += [{u + tuple(map(tuple, q)) + w: c for q, c in r.items()} for u in paths(Q, x, s) for w in paths(Q, t, y)]
    return out

def slot(Q, R, x, y, p): return len(paths(Q, x, y)) - rank(span(Q, R, x, y), p)

def hom(Q, R, i, y, p):
    """dim {(p_alpha) : sum alpha p_alpha in I} modulo (I(t(alpha), y))_alpha."""
    outs = [tuple(a) for a in Q.out_edges(i, keys=True)]
    img = [{(a,) + w: 1} for a in outs for w in paths(Q, a[1], y)]; I = span(Q, R, i, y)
    onto = rank(img + I, p) - rank(I, p)                      # rank of (p_alpha) -> sum alpha p_alpha in Lambda
    return sum(slot(Q, R, a[1], y, p) for a in outs) - onto

if __name__ == '__main__':
    e = lambda x, y, m=0: (x, y, m)
    A = L.build([(1, 2), (2, 3), (2, 3), (3, 4)], [{(e(1, 2), e(2, 3, 0)): 1, (e(1, 2), e(2, 3, 1)): 1},
                                                  {(e(2, 3, 0), e(3, 4)): 1, (e(2, 3, 1), e(3, 4)): -1}])
    Q, R = A.quiver, pr.relationsFrom(A); Qc, Rc = pr.mutateAtVertex(Q, R, 1)
    print('isMutable @1:', pr.isMutable(Q, R, 1)); print('child arrows:', sorted(Qc.edges(keys=True))); print('child relations:', Rc)
    rb, z = [a for a in Qc.edges(keys=True) if a[0] == 1][0], e(3, 4)
    fixed = Rc + [{(rb, z): 1}]
    for p in (0, 2, 3, 5, 32003):
        print('Q   ' if not p else 'F_%d' % p, ' slots (1*, v), v = 2, 3, 4:  End(T)', [hom(Q, R, 1, v, p) for v in (2, 3, 4)],
              ' library child', [slot(Qc, Rc, 1, v, p) for v in (2, 3, 4)], ' child + (rbar z = 0)', [slot(Qc, fixed, 1, v, p) for v in (2, 3, 4)])
    # the same family for every p: I = (ax + (p-1)ay, xz - yz), so that rbar z = p xz and axz is in I over Q but not over F_p
    for p in (2, 3, 5, 7):
        A = L.build([(1, 2), (2, 3), (2, 3), (3, 4)], [{(e(1, 2), e(2, 3, 0)): 1, (e(1, 2), e(2, 3, 1)): p - 1},
                                                      {(e(2, 3, 0), e(3, 4)): 1, (e(2, 3, 1), e(3, 4)): -1}])
        Q, R = A.quiver, pr.relationsFrom(A); Qc, Rc = pr.mutateAtVertex(Q, R, 1)
        print('coefficient %d, isMutable %s: slot (1*, 4), End(T) / library child: over F_%d %d / %d, over Q %d / %d' % (
            p - 1, pr.isMutable(Q, R, 1), p, hom(Q, R, 1, 4, p), slot(Qc, Rc, 1, 4, p), hom(Q, R, 1, 4, 0), slot(Qc, Rc, 1, 4, 0)))
