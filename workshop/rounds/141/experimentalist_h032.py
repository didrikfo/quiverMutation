"""Round 141 (experimentalist): H-032 with `refuseNonTilting` ON -- walk components per SNF(C + C^T) class of a Coxeter key group.

Group: n = 11 key group of 72 LNAs (13 + 59, E-318 / E-354), the key of 303305000; n = 12 group of 47 (14 + 33, E-314), the key
of 0040033030.  Census by my round-138 own code (Cartan from the name, int64 Faddeev key, own SNF).

Ball(L, side, D, flag) = every node the library walk
    search.mutationSearchDepthFirst(start, D, printOutput=False, visitor=..., visited=fingerprint.Visited(), refuseNonTilting=flag)
reaches (key guard and gate at defaults), start = LNA L (`root`) or pathAlgebra.dualPathAlgebra(L) (`dual`, nodes carried back by
dualPathAlgebra, as search.quiversReachedFrom(alsoDual=True) does).  Node identity = fingerprint.canonicalKey (LABELLED, E-164:
a relabelled meeting is missed, the conservative direction for joins).  For every node: its SNF(C + C^T) (library Cartan; C + C^T
is transpose-invariant) and, if it is a linear A_n with monomial relations, its LNA name (own reading, iso-invariant).

Join rule at depth d: LNAs A, B (same group) are JOINED if Ball_d(A) (root u dual) and Ball_d(B) share a canonical key, or one
contains the other as an LNA name.  With the flag on every step is a J = 0 library step (tilting, H-023 premise), so a join
is a derived-equivalence claim; components = union-find over the group.
Crossing detector: a node in Ball(A) whose SNF differs from A's (no join needed).  Power: the same detector with the flag OFF on
E-332's root 500033030 = dual(303305000) at depth 6 (known crossing at step 6).

modes (repository root; ball files go to $H032OUT, default /tmp/experimentalist141; library from $QMLIB, default '.'):
  plan N                         group, classes, duality orbits; nothing walked
  ball N NAME SIDE D on|off      one ball; JSON line on stdout (nodes, cross nodes, LNA hits, refusals, secs, mutation.py md5)
  batch N D on|off K M [TAIL]    balls (root and dual) of the M-th of K slices of the group (or of the SNF class with tail TAIL,
                                 e.g. 124), depth D; existing ball files are skipped, so a timed-out batch is resumed by rerunning it
  iso N D on|off [TAIL..]        relabelling-invariant meeting check (WL hash, then exact isomorphism) across components
  comp N D on|off [--labelled] [NAME:D2 ..]   (NAME:D2 = use NAME's depth-D2 balls) union-find (LNA hits, labelled meetings, then isomorphic meetings unless --labelled) from the ball files; components per SNF class; cross-class joins (must be 0 when on)
usage: timeout 10m .venv/bin/python -W ignore workshop/rounds/141/experimentalist_h032.py plan 11
"""
import sys, os, json, time, copy, pickle, hashlib, collections
LIB = os.environ.get('QMLIB', '.')   # library root; round 141 ran on a frozen `git archive 10c966ac quivermutation` (see submission)
sys.path.insert(0, '.'); sys.path.insert(0, 'workshop/rounds/138'); sys.path.insert(0, LIB)
import sympy as sp
from sympy.matrices.normalforms import smith_normal_form
import experimentalist_f057 as e138
sys.path.insert(0, LIB)   # e138 puts '.' first on import
from quivermutation import search, mutation, pathAlgebra, fingerprint, invariants
from quivermutation import nakayama as nk

OUT = os.environ.get('H032OUT', '/tmp/experimentalist141')
SEED = {11: '303305000', 12: '0040033030'}
MD5 = hashlib.md5(open(os.path.join(LIB, 'quivermutation/mutation.py'), 'rb').read()).hexdigest()[:10]
assert search.__file__.startswith(os.path.abspath(LIB)) or LIB == '.', search.__file__

def group(n):
    L = e138.all_lnas(n); k0 = e138.fast_key(e138.lna_cartan(n, e138.lna_intervals(SEED[n])[1]))
    G = [iv for iv in L if e138.fast_key(e138.lna_cartan(n, iv)) == k0]
    out = {}
    for iv in G:
        assert e138.coxeter_key(e138.lna_cartan(n, iv)) == e138.coxeter_key(e138.lna_cartan(n, e138.lna_intervals(SEED[n])[1]))
        out[e138.lna_name(n, iv)] = tuple(e138.snf(e138.sym(e138.lna_cartan(n, iv))))
    return out   # name -> SNF tuple

def snfOf(A):
    C = invariants.integerCartanMatrix(A); m = len(C)
    S = sp.Matrix([[int(C[i][j]) + int(C[j][i]) for j in range(m)] for i in range(m)])
    M = smith_normal_form(S, domain=sp.ZZ); return tuple(sorted(abs(int(M[i, i])) for i in range(m)))

def lnaName(A):
    try: r = e138.as_lna(A)
    except Exception: return None
    return r[0] if r else None

def fpath(n, name, side, D, flag): return os.path.join(OUT, 'n%d_%s_%s_d%d_%s.pkl' % (n, name, side, D, flag))

def ball(n, name, side, D, flag, snf0=None):
    os.makedirs(OUT, exist_ok=True)
    L = nk.LinearNakayamaAlgebra.fromClassName(name)
    s = pathAlgebra.dualPathAlgebra(L) if side == 'dual' else L
    snf0 = snf0 or snfOf(L)
    keys = {}; lnas = set(); none = [0]; refusals = [0]; visits = [0]
    tilt = mutation.isTiltingAtVertex
    def spy(a, v):
        t = tilt(a, v)
        if not t: refusals[0] += 1
        return t
    def visit(A, path):
        visits[0] += 1
        B = pathAlgebra.dualPathAlgebra(A) if side == 'dual' else A
        k = fingerprint.canonicalKey(B)
        if k is None: none[0] += 1; return
        if k in keys: return
        nm = lnaName(B); keys[k] = (snfOf(B) == snf0, len(path))
        if nm: lnas.add(nm)
    mutation.isTiltingAtVertex = spy; t0 = time.time()
    try:
        search.mutationSearchDepthFirst(copy.deepcopy(s), D, printOutput=False, visitor=visit, visited=fingerprint.Visited(),
                                        refuseNonTilting=(flag == 'on'))
    finally: mutation.isTiltingAtVertex = tilt
    secs = round(time.time() - t0, 1)
    pickle.dump(dict(keys=keys, lnas=lnas), open(fpath(n, name, side, D, flag), 'wb'))
    rec = dict(n=n, name=name, side=side, D=D, flag=flag, nodes=len(keys), cross=sum(1 for c, _ in keys.values() if not c),
               noKey=none[0], visits=visits[0], lnaHits=sorted(lnas - {name}), nonTiltingCalls=refusals[0], secs=secs, md5=MD5)
    print(json.dumps(rec), flush=True); return rec

def batch(n, D, flag, K, M, tail=None):
    G = group(n)
    if tail: G = {k: v for k, v in G.items() if ''.join(map(str, v[-3:])) == tail}
    for j, name in enumerate(sorted(G)):
        if j % K != M: continue
        for side in ('root', 'dual'):
            if not os.path.exists(fpath(n, name, side, D, flag)): ball(n, name, side, D, flag, G[name])

def comp(n, D, flag, isoJoin=True, deeper=()):
    G = group(n); names = sorted(G); par = {x: x for x in names}
    def f(x):
        while par[x] != x: par[x] = par[par[x]]; x = par[x]
        return x
    owner = {}; crossJoin = []; why = collections.Counter(); crossNodes = 0; missing = []
    for nm in names:
        for side in ('root', 'dual'):
            p = fpath(n, nm, side, D, flag)
            for dn in deeper:   # NAME:D2 -- use that LNA's depth-D2 balls instead (a join through any finite walk is a join)
                if dn.split(':')[0] == nm: p = fpath(n, nm, side, int(dn.split(':')[1]), flag)
            if not os.path.exists(p): missing.append((nm, side)); continue
            b = pickle.load(open(p, 'rb')); crossNodes += sum(1 for c, _ in b['keys'].values() if not c)
            for o in b['lnas']:
                if o in G and f(o) != f(nm):
                    why['lnaHit'] += 1; (crossJoin.append((nm, o, 'lna')) if G[o] != G[nm] else None); par[f(o)] = f(nm)
            for k in b['keys']:
                if k in owner:
                    o = owner[k]
                    if f(o) != f(nm):
                        why['meet'] += 1; (crossJoin.append((nm, o, 'meet')) if G[o] != G[nm] else None); par[f(o)] = f(nm)
                else: owner[k] = nm
    if isoJoin:   # relabelling-invariant meetings: WL hash (with coefficients), then exact isomorphism; sound (iso presentations)
        import networkx as nx
        from networkx.algorithms.isomorphism import categorical_node_match, categorical_edge_match
        byHash = collections.defaultdict(list)
        for k, nm in owner.items():
            byHash[nx.weisfeiler_lehman_graph_hash(keyGraph(k, True), node_attr='t', edge_attr='t', iterations=4)].append((nm, k))
        nm_, em_ = categorical_node_match('t', None), categorical_edge_match('t', None)
        for h, v in byHash.items():
            for i in range(len(v)):
                for j in range(i + 1, len(v)):
                    (a, ka), (b, kb) = v[i], v[j]
                    if f(a) == f(b): continue
                    why['isoChecked'] += 1
                    if nx.is_isomorphic(keyGraph(ka, True), keyGraph(kb, True), node_match=nm_, edge_match=em_):
                        why['isoMeet'] += 1; (crossJoin.append((a, b, 'iso')) if G[a] != G[b] else None); par[f(a)] = f(b)
    byClass = collections.defaultdict(lambda: collections.Counter())
    for nm in names: byClass[G[nm][-3:]][f(nm)] += 1
    members = collections.defaultdict(list)
    for nm in names: members[f(nm)].append(nm)
    rec = dict(n=n, D=D, flag=flag, missing=len(missing), crossNodes=crossNodes, crossJoins=len(crossJoin), crossJoinList=crossJoin[:5],
               joins=dict(why), classes={str(c): dict(size=sum(v.values()), components=len(v), sizes=sorted(v.values(), reverse=True))
                                         for c, v in byClass.items()},
               members=sorted(([G[v[0]][-3:]] + sorted(v) for v in members.values()), key=lambda x: (x[0], -len(x))))
    print(json.dumps(rec), flush=True)

def keyGraph(k, coeffs=False):
    """relabelling-invariant graph of a canonical key: vertex nodes, arrow nodes, relation and term nodes; term -> arrow edges carry
    the position.  Coefficients are dropped unless `coeffs` (then on the relation -> term edge).  Isomorphic graphs <=> same
    presentation up to renaming vertices and parallel arrows (and, without `coeffs`, the coefficients)."""
    import networkx as nx
    edges, rels = k; g = nx.DiGraph()
    named = collections.defaultdict(set)   # arrow keys are networkx edge keys, not 0..m-1
    for rel in rels:
        for path, c in rel:
            for (a, b, i) in path: named[(a, b)].add(i)
    for (a, b, m) in edges:
        ids = sorted(named[(a, b)]); assert len(ids) <= m, (a, b, m, ids)
        for i in ids + [('pad', j) for j in range(m - len(ids))]:
            e = ('a', a, b, i); g.add_node(e, t='arrow'); g.add_node(('v', a), t='v'); g.add_node(('v', b), t='v')
            g.add_edge(('v', a), e, t='src'); g.add_edge(e, ('v', b), t='tgt')
    for j, rel in enumerate(rels):
        g.add_node(('r', j), t='rel')
        for jj, (path, c) in enumerate(rel):
            T = ('t', j, jj); g.add_node(T, t='term'); g.add_edge(('r', j), T, t='has%s' % (c if coeffs else ''))
            for pos, (a, b, i) in enumerate(path): g.add_edge(T, ('a', a, b, i), t='p%d' % pos)
    return g

def iso(n, D, flag, tails=None):
    """Can the labelled keys hide a join?  WL hash of keyGraph for every node of every ball; a hash shared by two components is
    checked by exact graph isomorphism.  Prints shared hashes and confirmed isomorphic cross-component pairs (per class pair)."""
    import networkx as nx
    from networkx.algorithms.isomorphism import categorical_node_match, categorical_edge_match
    G = group(n); names = sorted(G); par = {x: x for x in names}
    def f(x):
        while par[x] != x: par[x] = par[par[x]]; x = par[x]
        return x
    balls = {}
    for nm in names:
        if tails and ''.join(map(str, G[nm][-3:])) not in tails: continue
        for side in ('root', 'dual'):
            p = fpath(n, nm, side, D, flag)
            if os.path.exists(p): balls[(nm, side)] = pickle.load(open(p, 'rb'))
    owner = {}
    for (nm, side), b in balls.items():
        for o in b['lnas']:
            if o in par: par[f(o)] = f(nm)
        for k in b['keys']:
            if k in owner: par[f(owner[k])] = f(nm)
            else: owner[k] = nm
    t0 = time.time(); byHash = collections.defaultdict(dict)   # hash -> {component: key}
    for k, nm in owner.items():
        h = nx.weisfeiler_lehman_graph_hash(keyGraph(k), node_attr='t', edge_attr='t', iterations=4)
        byHash[h].setdefault(f(nm), k)
    shared = {h: v for h, v in byHash.items() if len(v) > 1}
    nm_, em_ = categorical_node_match('t', None), categorical_edge_match('t', None)
    confirmed = collections.Counter(); checked = 0
    for h, v in shared.items():
        items = list(v.items())
        for i in range(len(items)):
            for j in range(i + 1, len(items)):
                checked += 1
                if nx.is_isomorphic(keyGraph(items[i][1]), keyGraph(items[j][1]), node_match=nm_, edge_match=em_):
                    confirmed[(G[items[i][0]][-3:] == G[items[j][0]][-3:], items[i][0], items[j][0])] += 1
    print(json.dumps(dict(n=n, D=D, flag=flag, balls=len(balls), distinctKeys=len(owner), hashes=len(byHash),
                          sharedHashes=len(shared), pairsChecked=checked,
                          isoAcrossComponents=[[str(a), b, c, m] for (a, b, c), m in sorted(confirmed.items())],
                          secs=round(time.time() - t0, 1))), flush=True)

def plan(n):
    G = group(n); by = collections.defaultdict(list)
    for nm, s in G.items(): by[s[-3:]].append(nm)
    print('n = %d key group of %s: %d LNAs; mutation.py md5 %s' % (n, SEED[n], len(G), MD5))
    for s, v in sorted(by.items()):
        orb = {min(x, e138.lna_name(n, e138.dual_iv(n, e138.lna_intervals(x)[1]))) for x in v}
        print('  SNF tail %s: %d LNAs, %d duality orbits: %s' % (s, len(v), len(orb), ' '.join(sorted(v))))

if __name__ == '__main__':
    A = sys.argv[1:]
    if A[0] == 'plan': plan(int(A[1]))
    elif A[0] == 'ball': ball(int(A[1]), A[2], A[3], int(A[4]), A[5])
    elif A[0] == 'batch': batch(int(A[1]), int(A[2]), A[3], int(A[4]), int(A[5]), *(A[6:7]))
    elif A[0] == 'iso': iso(int(A[1]), int(A[2]), A[3], A[4:] or None)
    elif A[0] == 'comp': comp(int(A[1]), int(A[2]), A[3], '--labelled' not in A,
                                 [x for x in A[4:] if ':' in x])
