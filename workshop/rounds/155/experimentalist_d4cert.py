"""Round 155 (experimentalist), T5 / H-023: E-389's Lemma-H-only certificate (toolsmith_lemmah.certify, round 154,
imported UNCHANGED) at depth 4, where E-390 shows Cartan matrix + profile do not pin the child.

  hits      E-390's 12 depth-4 'other' hit children (skeptic round 154, table rows 'other'): certify the library child
            (expect YES), then certify every flat degeneration of the child (skeptic_degen.degenerations, imported
            unchanged, same rng/tries/sparse as skeptic's `walk` reproduction: Random(154), 80 tries, sparse).
            Plants with the same profile and a different delta = dim Der_E are certified non-isomorphic (truth NO,
            iso-free); same-profile equal-delta plants have truth open; profile-changing plants are same-Cartan.
            Then B' at a4 (toolsmith_lemmah.bprime, unchanged): truth NO.
  ball N NR SEED LO HI [--depth D] [--plan] [--degen K]
            depth-D F balls (default 4) from NR random LNAs of length N (rng SEED over the whole index range; the
            roots E-390's hunt used, seed 154, are excluded), roots LO..HI-1 of that list (for shards). Same walk and
            dedup as E-389 (literal algebra keys, each step once, acyclic children expanded). Every gate-admitted step
            is certified; tallies split by depth and by child kind ('other' = experimentalist_bprime.is_other).
            --degen K: on each depth-4 'other' child also run K sparse flat degenerations and certify the
            same-profile ones (fresh held-out plants).
usage (repo root):
  timeout 10m .venv/bin/python -W ignore workshop/rounds/155/experimentalist_d4cert.py hits
  timeout 10m .venv/bin/python -W ignore workshop/rounds/155/experimentalist_d4cert.py ball 10 60 155 0 15 [--degen 20]
"""
import sys, time, random, collections, warnings, zlib
sys.path.insert(0, '.'); sys.path.insert(0, 'workshop/rounds/154'); sys.path.insert(0, 'workshop/rounds/153')
warnings.simplefilter('ignore')
import networkx as nx
import toolsmith_lemmah as TL                     # certify, bprime, nolib (round 154, unchanged)
import skeptic_degen as D                         # degenerations (round 154, unchanged)
import experimentalist_bprime as BP               # is_other, derE (round 153)
from experimentalist_bprime import E, R143
from quivermutation import procedure as pr, mutation, nakayama as nk

HITS = [('303500030', 'F4F4F8F9'), ('303500030', 'F4F4F9F8'), ('10:505', 'F3F3F5F6'), ('10:505', 'F3F5F6F3'),
        ('10:3173', 'F1F1F5F6'), ('10:3173', 'F1F1F6F5'), ('10:3984', 'F3F3F6F7'), ('10:3984', 'F3F3F7F6'),
        ('11:6656', 'F2F2F6F7'), ('11:6656', 'F2F2F7F6'), ('11:12694', 'F4F4F7F8'), ('11:12694', 'F4F4F8F7')]

def root(name):
    if ':' in name:
        nn, ii = map(int, name.split(':')); return nk.LinearNakayamaAlgebra.allOfLength(nn)[ii]
    return nk.LinearNakayamaAlgebra.fromClassName(name)

def degen_controls(A, k, ch, tries, rng, out, pre):
    """certify every flat degeneration of the library child; classify truth by profile and delta."""
    Q, rels = A.quiver, pr.relationsFrom(A)
    nodes, arrows, crels = E.child_data(ch)
    P0 = R143.profile_alg(nodes, arrows, crels); d0 = None; res = collections.Counter()
    D.SPARSE[0] = True
    for how, R2 in D.degenerations(nodes, arrows, crels, tries, rng):
        if R143.profile_alg(nodes, arrows, R2) != P0: cls = 'profile differs (same Cartan)'
        else:
            if d0 is None: d0 = BP.derE(nodes, arrows, crels)
            d = BP.derE(nodes, arrows, R2)
            cls = 'same profile, delta differs (truth NO)' if d != d0 else 'same profile, delta equal (truth open)'
        r = TL.certify(Q, rels, k, ch.quiver, R2)
        res[(cls, r['verdict'], r.get('why', '') if r['verdict'] != 'YES' else '')] += 1
        out[(pre, cls, r['verdict'], r.get('why', '') if r['verdict'] != 'YES' else '')] += 1
        if r['verdict'] == 'YES' and 'truth NO' in cls: print('   !!! SOUNDNESS: YES on a certified non-iso plant', how, flush=True)
    return res

def hits():
    out = collections.Counter(); t0 = time.time()
    for name, mvs in HITS:
        A = root(name); mv = [int(x) for x in mvs.split('F')[1:]]
        for k in mv[:-1]: A = TL.J.child_of(A, k)
        k = mv[-1]; ch = TL.J.child_of(A, k)
        Q, rels = A.quiver, pr.relationsFrom(A)
        nodes, arrows, crels = E.child_data(ch)
        t1 = time.time(); r = TL.certify(Q, rels, k, ch.quiver, pr.relationsFrom(ch)); dt = time.time() - t1
        out[('E-390 other hit child', r['verdict'], r.get('why', '') if r['verdict'] != 'YES' else '')] += 1
        res = degen_controls(A, k, ch, 80, random.Random(154), out, 'degeneration plant')
        print('%-10s %s  other=%s  child: %s (dimE %s, %.2f s)  plants: %s' % (name, mvs, BP.is_other(nodes, arrows, crels),
              r['verdict'], r.get('dimE'), dt, dict(res)), flush=True)
    TL.bprime(out)
    TL.report(out, t0)

def ball(n, nr, seed, lo, hi, depth, plan, degen):
    L = nk.LinearNakayamaAlgebra.allOfLength(n)
    excl = set(random.Random(154).sample(range(len(L)), {10: 25, 11: 15}.get(n, 0)))   # E-390's hunt roots
    rng = random.Random(seed); idx = [i for i in sorted(rng.sample(range(len(L)), nr + len(excl))) if i not in excl][:nr]
    roots = idx[lo:hi]
    print('n = %d, %d LNAs total, sample %d (seed %d), roots %d..%d: %s' % (n, len(L), nr, seed, lo, hi, roots), flush=True)
    out = collections.Counter(); t0 = time.time()
    def key_of(A):
        return (tuple(sorted(A.quiver.nodes)), tuple(sorted(A.quiver.edges(keys=True))),
                tuple(sorted(tuple(sorted(dict(r).items())) for r in pr.relationsFrom(A))))
    for li in roots:
        seenA = {}; seenStep = set()          # per-root dedup (as E-390's hunt); steps counted once per ball
        def go(A, d, tg):
            kA = key_of(A)
            if seenA.get(kA, 99) <= d: return
            seenA[kA] = d
            for k in sorted(A.quiver.nodes):
                if not mutation.mutationIsPossibleAtVertex(A, k): continue
                out[('steps (walk)', 'd%d' % d)] += 1
                if plan and d == depth: continue
                ch = TL.J.child_of(A, k)
                if (kA, k) not in seenStep and not plan:
                    seenStep.add((kA, k))
                    if ch is None: out[('child illegal (child_of None)', 'd%d' % d)] += 1
                    else:
                        Q, rels = A.quiver, pr.relationsFrom(A)
                        t1 = time.time(); r = TL.certify(Q, rels, k, ch.quiver, pr.relationsFrom(ch)); out['time'] += time.time() - t1
                        acyc = nx.is_directed_acyclic_graph(ch.quiver)
                        kind = 'acyclic' if acyc else 'cyclic child'
                        if acyc and BP.is_other(*E.child_data(ch)): kind = 'other'
                        out[('d%d' % d, kind, r['verdict'], r.get('why', '') if r['verdict'] != 'YES' else '')] += 1
                        if r['verdict'] != 'YES': print('  NOT YES: LNA%d %s F%d %s' % (li, tg, k, r), flush=True)
                        if degen and d == depth and kind == 'other':
                            res = degen_controls(A, k, ch, degen, random.Random(zlib.crc32(repr((li, tg, k)).encode())), out, 'd4 other: plant')
                            if any('truth NO' in c[0] for c in res):
                                print('  held-out plant(s) at LNA%d %sF%d: %s' % (li, tg, k, dict(res)), flush=True)
                if ch is not None and nx.is_directed_acyclic_graph(ch.quiver) and d < depth: go(ch, d + 1, tg + 'F%d' % k)
        go(L[li], 1, '')
    TL.report(out, t0)

if __name__ == '__main__':
    a = sys.argv[1:]
    A0 = nk.LinearNakayamaAlgebra.fromClassName('3060000')
    with TL.nolib():
        try: pr.relationsFrom(A0); print('GUARD BROKEN'); sys.exit(1)
        except RuntimeError: print('guard control: library relationsFrom raises inside nolib() -- ok', flush=True)
    if a[0] == 'hits': hits()
    elif a[0] == 'ball':
        pos = [x for i, x in enumerate(a[1:]) if not x.startswith('--') and (i == 0 or not a[i].startswith('--'))]
        opt = lambda nm, df: int(a[a.index(nm) + 1]) if nm in a else df
        ball(int(pos[0]), int(pos[1]), int(pos[2]), int(pos[3]), int(pos[4]), opt('--depth', 4), '--plan' in a, opt('--degen', 0))
