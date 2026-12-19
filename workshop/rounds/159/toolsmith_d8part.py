"""Round 159 (toolsmith, answer to review item 4): H-032, the 14-class (SNF tail 1,1,20) of the n = 12 group of 47 --
the depth-8 balls that fit a 10-minute command singly, compared with depth-7 balls of the rest.

Same walk as round 147's `ball` (flag on, F only, gate and key guard at defaults), called with log=False; one JSON line per
ball appended to workshop/rounds/159/toolsmith_d8part.jsonl. Pickles to $H032OUT (scratch; not committed).

usage (repository root), each command one ball:
  H032OUT=<dir> timeout 10m .venv/bin/python -W ignore workshop/rounds/159/toolsmith_d8part.py ball NAME SIDE D
  H032OUT=<dir> timeout 10m .venv/bin/python -W ignore workshop/rounds/159/toolsmith_d8part.py list     # the 15 small d8 balls
  H032OUT=<dir> timeout 10m .venv/bin/python -W ignore workshop/rounds/159/toolsmith_d8part.py comp 7   # pure depth 7 (baseline)
  H032OUT=<dir> timeout 10m .venv/bin/python -W ignore workshop/rounds/159/toolsmith_d8part.py comp 8   # d8 pickle where present, else d7
A depth-8 ball contains the depth-7 ball of the same root (fingerprint.Visited keeps the largest remaining depth), so the
mixed set is a sub-walk of the full depth-8 run: a join found in it is a join; no join excludes nothing.
"""
import sys, os, json
sys.path.insert(0, '.'); sys.path.insert(0, 'workshop/rounds/147')
os.environ['T10TAIL'] = '1,1,20'
import toolsmith_t10d12 as t147
e141 = t147.e141
OUT = 'workshop/rounds/159/toolsmith_d8part.jsonl'
CAP = 600

def small():
    shards, G = t147.plan(8, quiet=True)
    est = {}
    O = t147.old()
    N = {(r['name'], r['side'], r['D']): r for r in map(json.loads, open(t147.LOG)) if r['flag'] == 'on' and r['n'] == 12}
    s = lambda nm, side, d: N[(nm, side, d)]['secs'] if (nm, side, d) in N else t147.SPEED * O[(nm, side, d)]['secs']
    for sh in shards:
        for nm, side in sh:
            a, b = s(nm, side, 7), s(nm, side, 6); est[(nm, side)] = a * a / b
    return sorted([x for x in est if est[x] < CAP], key=lambda x: -est[x]), est, G

if __name__ == '__main__':
    a = sys.argv[1:]
    if a[0] == 'list':
        S, est, G = small()
        for x in S: print(x[0], x[1], round(est[x]))
        print(len(S), 'balls predicted <', CAP, 's;', round(sum(est[x] for x in S)), 'CPU-s;',
              len(est) - len(S), 'not:', ' '.join('%s:%s' % x for x in est if x not in S))
    elif a[0] == 'ball':
        nm, side, D = a[1], a[2], int(a[3]); G = e141.group(12)
        rec = t147.ball(12, nm, side, D, 'on', G[nm], log=False)
        with open(OUT, 'a') as f: f.write(json.dumps(rec) + '\n')
    elif a[0] == 'comp':
        D = int(a[1]); f0 = e141.fpath; used = []
        def fp(n, nm, side, d, flag):
            p = f0(n, nm, side, D, flag)
            if D == 8 and not os.path.exists(p): p = f0(n, nm, side, 7, flag)
            elif D == 8: used.append('%s:%s' % (nm, side))
            return p
        e141.fpath = fp
        e141.comp(12, 7, 'on', True)
        print('depth-8 balls used:', len(set(used)), ' '.join(sorted(set(used))))
