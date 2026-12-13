"""Round 153, response to the theorist's review of experimentalist.md.

  syz N        for every sampled 'other' child at n = N (and the three controls with N = 0): per slot (x, y), are the
               generating vectors u.r.w (r a relation, u, w paths) linearly independent in kQ(x, y)?  If they are in every
               slot, a plant with the same number of relations (or fewer) can never span MORE than the child's ideal in a
               slot, so REPAIR can never reject.  Also counts relations whose slot holds only their own support
               (then SWAP / EXTEND / IDENT have nothing to move to) and children where that holds for every relation.
  wide N LO HI MINMX
               the referee's wider family (review of round 153, item 4; copied from the referee's t2.py / run2.py unchanged
               in substance): coefficients {1, -1, 2, 3, -1/2}, plus up to 400 random TRIPLES of single changes per child,
               with REPAIR; children with max paths in a slot >= MINMX; 480 s time cap.
Run from the repository root.
"""
import sys, json, collections, random, itertools, time
sys.path.insert(0, 'workshop/rounds/153')
_argv = sys.argv[1:]; sys.argv = ['x']
import experimentalist_bprime as X
from experimentalist_bprime import SL, E, R143, rref, Fraction


def overlap_stats(nodes, arrows, rels, rng=random.Random(153)):
    A = SL.Alg(nodes, arrows, rels)
    # generic coefficients on every relation's support (random nonzero rationals): does any slot then span MORE than
    # the child's ideal?  That is a coefficient-sensitive (binomial) syzygy, the kind REPAIR rejects on.
    gen = [{p: Fraction(rng.randint(1, 997), rng.randint(1, 997)) * rng.choice((1, -1)) for p in r} for r in rels]
    dep_slots = []; sens = []
    for (x, y), B in A.P.items():
        if x == y or not B: continue
        ix = {p: i for i, p in enumerate(B)}
        rk = []
        for RR in (rels, gen):
          rows = []
          for r in RR:
            p0 = next(iter(r)); a, b = p0[0][0], p0[-1][1]
            for u in A.P.get((x, a), []):          # same enumeration as REPAIR (repair_fn) uses
                for w in A.P.get((b, y), []):
                    v = [Fraction(0)] * len(B)
                    for p, c in r.items(): v[ix[u + p + w]] += Fraction(c)
                    rows.append(v)
          rk.append(len(rref(rows)[0]) if rows else 0)
        if rows and rk[0] < len(rows): dep_slots.append(((x, y), len(rows), rk[0]))
        if rk[1] > rk[0]: sens.append(((x, y), rk[0], rk[1]))
    alone = 0
    for r in rels:
        p0 = next(iter(r)); S = [q for q in A.P[(p0[0][0], p0[-1][1])] if len(q) >= 2]
        alone += all(q in r for q in S)
    mx = max(len(v) for v in A.P.values())
    return dep_slots, sens, alone, len(rels), mx


def syz(n):
    if n == 0:
        items = []
        for w, dd in (('a', 4), ('a', 5), ('b', 5)):
            for d, mv, A, k, ch in R143.steps(w):
                if d == dd: items.append(('%s%d %s' % (w, d, mv), ch))
    else:
        S = json.load(open('workshop/rounds/153/experimentalist_bprime_sample_n%d.json' % n))['other']
        items = ((j, X.replay(n, li, moves)[2]) for j, (li, moves, d) in enumerate(S))
    c = collections.Counter(); t0 = time.time()
    for tag, ch in items:
        nodes, arrows, rels = E.child_data(ch)
        dep, sens, alone, nr, mx = overlap_stats(nodes, arrows, rels)
        c[('max paths', mx, 'with a coefficient-sensitive slot (generic coefficients span more)')] += bool(sens)
        if sens: print('  coefficient-sensitive slots', tag, 'maxpaths', mx, sens[:3], flush=True)
        c['children'] += 1; c[('max paths', mx, 'children')] += 1
        c[('max paths', mx, 'with a dependent slot (overlap syzygy)')] += bool(dep)
        c[('max paths', mx, 'every relation alone in its slot (no SWAP/EXTEND/IDENT possible)')] += alone == nr
        c['relations'] += nr; c['relations alone in their slot'] += alone
        if dep and (n == 0 or c['printed'] < 3):
            c['printed'] += 1; print('  dependent slots', tag, 'maxpaths', mx, dep[:3], flush=True)
    print('n = %s, %.0f s' % (n or 'controls', time.time() - t0))
    for kk, v in sorted(c.items(), key=str): print('  ', v, kk)


def wide(n, lo, hi, minmx):
    X.COEF = (1, -1, 2, 3, Fraction(-1, 2))
    orig = X.candidates
    def cand2(nodes, arrows, rels, rng=random.Random(7)):
        res = orig(nodes, arrows, rels)
        singles = collections.defaultdict(list)
        for kind, R2 in res:
            if kind.startswith('PAIR'): continue
            i = next(t for t, (a, b) in enumerate(zip(R2, rels)) if a != b)
            singles[i].append((kind, R2[i]))
        trip = []
        for i, j, l in itertools.combinations(sorted(singles), 3):
            for (k1, n1), (k2, n2), (k3, n3) in itertools.product(singles[i], singles[j], singles[l]):
                R2 = [n1 if t == i else n2 if t == j else n3 if t == l else rr for t, rr in enumerate(rels)]
                trip.append(('TRIP:%s+%s+%s' % (k1, k2, k3), R2))
        if len(trip) > 400: trip = rng.sample(trip, 400)
        return res + trip
    X.candidates = cand2
    S = json.load(open('workshop/rounds/153/experimentalist_bprime_sample_n%d.json' % n))['other']
    out = collections.Counter(); t0 = time.time(); done = 0
    for j in range(lo, min(hi, len(S))):
        li, moves, d = S[j]; A, k, ch = X.replay(n, li, moves)
        nodes, arrows, rels = E.child_data(ch)
        mx = max(len(v) for v in SL.Alg(nodes, arrows, rels).P.values())
        if mx < minmx: continue
        v = X.classify_step(A, k, ch, 3000, random.Random(j), 'n%d #%d mx%d' % (n, j, mx), out, verbose=False)
        done += 1
        if not v.startswith('NONE'): print('HIT', j, mx, v, flush=True)
        if time.time() - t0 > 480: break
    print('wide n = %d, %d..%d, minmx %d: children %d, %.0f s' % (n, lo, hi, minmx, done, time.time() - t0))
    st = collections.Counter()
    for kk, v in out.items():
        if kk[0] == 'stratum plant': st[(kk[1].split(':')[0].split('+')[0][:5], kk[2])] += v
        else: print('  ', v, kk)
    print('  stratum by first move:', dict(st))


if __name__ == '__main__':
    if _argv[0] == 'syz': syz(int(_argv[1]))
    elif _argv[0] == 'wide': wide(*map(int, _argv[1:5]))
