"""Round 141 (experimentalist): planted-error controls for `experimentalist_h032.py comp` (the join / crossing bookkeeping).

Copies the n = 11 depth-3 refusal-on ball files to $H032OUT/plant/ and plants
  (a) an LNA hit: the 59-class LNA 030033030 into the LNA set of 13-class 003033030's root ball;
  (b) a relabelled node: one node of 030033030's root ball, vertices renamed by the reversal v -> 12 - v (so its labelled key is
      new and no labelled meeting can see it), into 500033030's root ball;
then runs `comp 11 3 on` (iso joins) and `comp 11 3 on --labelled` on each plant directory separately.
Expected: (a) caught by both (crossJoins >= 1, type lna); (b) caught by the iso rule only (type iso), missed by --labelled.
usage: timeout 10m .venv/bin/python -W ignore workshop/rounds/141/experimentalist_plant.py
"""
import os, sys, glob, shutil, pickle, subprocess, json
sys.argv = sys.argv[:1]
sys.path.insert(0, 'workshop/rounds/141')
import experimentalist_h032 as h

def relabel(k, s):
    edges, rels = k
    E = tuple(sorted((s(a), s(b), m) for a, b, m in edges))
    R = tuple(sorted(tuple(sorted((tuple((s(a), s(b), i) for a, b, i in path), c) for path, c in rel)) for rel in rels))
    return (E, R)

base = h.OUT
for tag in ('a', 'b'):
    d = os.path.join(base, 'plant_' + tag); shutil.rmtree(d, ignore_errors=True); os.makedirs(d)
    for f in glob.glob(os.path.join(base, 'n11_*_d3_on.pkl')): shutil.copy(f, d)
    if tag == 'a':
        f = os.path.join(d, 'n11_003033030_root_d3_on.pkl'); b = pickle.load(open(f, 'rb')); b['lnas'].add('030033030')
    else:
        src = pickle.load(open(os.path.join(d, 'n11_030033030_root_d3_on.pkl'), 'rb'))
        k = sorted(src['keys'], key=repr)[len(src['keys']) // 2]; k2 = relabel(k, lambda v: 12 - v)
        f = os.path.join(d, 'n11_500033030_root_d3_on.pkl'); b = pickle.load(open(f, 'rb'))
        assert k2 not in b['keys'] and all(k2 not in pickle.load(open(g, 'rb'))['keys'] for g in glob.glob(d + '/*.pkl'))
        b['keys'][k2] = (False, 3)
    pickle.dump(b, open(f, 'wb'))
    for extra in ([], ['--labelled']):
        env = dict(os.environ, H032OUT=d)
        out = subprocess.run([sys.executable, '-W', 'ignore', 'workshop/rounds/141/experimentalist_h032.py', 'comp', '11', '3', 'on'] + extra,
                             env=env, capture_output=True, text=True).stdout
        r = json.loads(out)
        print('plant (%s) %-10s crossJoins %d %s crossNodes %d joins %s' % (tag, ' '.join(extra) or 'iso', r['crossJoins'],
              r['crossJoinList'], r['crossNodes'], r['joins']), flush=True)
