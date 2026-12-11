"""Round-151 response controls for skeptic_endtab.py `transport` (review items 1 and 3).

Per row of the 16 E-357 steps (same steps(), same toolsmith certify table):
  hslots  = slots (X,Y) whose homotopy span (my Bnd) is nonzero
  hq      = those slots that ALSO have Hom(T_X,T_Y) != 0 (the only place a quotient by homotopy is visible to TRAN)
  HSHIFT  = for every hq slot separately: toolsmith's basis vector 0 + my first boundary vector (truth SAME)
  CHAIN   = first diagonal and first off-diagonal slot with a basis and a non-cycle variable: toolsmith's basis vector 0 + one variable e_v with e_v not in Z (truth NO:chain)
Run from the repo root:  timeout 10m .venv/bin/python -W ignore workshop/rounds/151/skeptic_endtab_ctrl.py
"""
import sys, collections, itertools, time
sys.path.insert(0, 'workshop/rounds/151'); sys.path.insert(0, 'workshop/rounds/149')
import skeptic_endtab as SE
import toolsmith_si as TS


def ts_comb(Et, X, Y, a):
    var = Et.V[(X, Y)][0]
    return {var[i]: c for i, c in enumerate(Et.basis[(X, Y)][a]) if c}


def add(c1, c2):
    out = collections.Counter(c1)
    for k, v in c2.items(): out[k] += v
    return {k: v for k, v in out.items() if v}


def main():
    tally = collections.Counter(); t0 = time.time()
    print('key: hslots = slots with nonzero homotopy span; hq = of those, slots with Hom != 0; '
          'HSHIFT = basis vector 0 + a boundary, per hq slot (truth SAME); CHAIN = basis vector 0 + non-cycle variable, first diagonal and first off-diagonal slot where one exists (truth NO:chain)')
    for w in ('b', 'a'):
        for d, mv, A, k, ch in SE.steps(w):
            mine = SE.EndTab(A, k).table(); Et = TS.certify(A, k, ch)['table']; n = len(mine.T)
            base = SE.transport(mine, Et)
            hs = [(X, Y) for X, Y in itertools.product(range(n), repeat=2) if mine.Bnd[(X, Y)]]
            hq = [xy for xy in hs if mine.bas[xy]]
            hres = []
            for (X, Y) in hq:
                var = mine.var[(X, Y)][0]
                bnd = {var[i]: c for i, c in mine.Bnd[(X, Y)][0].items()}
                cs = [ts_comb(Et, X, Y, a) for a in range(len(Et.basis[(X, Y)]))]
                cs[0] = add(cs[0], bnd)
                hres.append(SE.transport(mine, Et, combs={(X, Y): cs}))
            chains = []
            for diag in (True, False):
             for X, Y in itertools.product(range(n), repeat=2):
                if not Et.basis[(X, Y)] or (X == Y) != diag: continue
                var = mine.var[(X, Y)][0]; hit = None
                for v in var:
                    try: mine.coords(X, Y, {mine.var[(X, Y)][1][v]: 1})
                    except SE.NotChain: hit = v; break
                if hit is None: continue
                cs = [ts_comb(Et, X, Y, a) for a in range(len(Et.basis[(X, Y)]))]
                cs[0] = add(cs[0], {hit: 1})
                r = SE.transport(mine, Et, combs={(X, Y): cs})
                chains.append('(%d,%d) %s' % (mine.lab[X], mine.lab[Y], r))
                tally[('CHAIN diag' if diag else 'CHAIN offdiag', r.split('(')[0])] += 1
                break
            for h in hres: tally[('HSHIFT', h)] += 1
            tally[('rows with hslots', bool(hs))] += 1; tally[('rows with hq', bool(hq))] += 1
            print('%s%d %-4s k=%d | TRAN %s | hslots %d hq %s | HSHIFT %s | CHAIN %s' % (
                w, d, mv, k, base, len(hs), [(mine.lab[X], mine.lab[Y]) for X, Y in hq] or '-',
                ' '.join(hres) or '-', ' ; '.join(chains) or 'none'), flush=True)
    print('tally:', dict(tally)); print('time %.0f s' % (time.time() - t0))


if __name__ == '__main__':
    main()
