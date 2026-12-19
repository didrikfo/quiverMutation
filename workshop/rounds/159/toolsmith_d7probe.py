"""Round 159 (toolsmith): T10 / H-032, one 33-class ball of the n = 12 group of 47 at depth 7, flag on vs off.

Calls round 147's `ball` (toolsmith_t10d12.py, same walk, keys, SNF test) with log=False, so the round-147 jsonl is
untouched; one JSON line per ball is appended to workshop/rounds/159/toolsmith_d7probe.jsonl. Ball pickles go to
$H032OUT (set it to a scratch directory; not committed).

usage (repository root):
  timeout 10m .venv/bin/python -W ignore workshop/rounds/159/toolsmith_d7probe.py NAME root|dual D on|off
  timeout 10m .venv/bin/python -W ignore workshop/rounds/159/toolsmith_d7probe.py diff NAME SIDE D   (on vs off pickles)
"""
import sys, os, json, pickle
sys.path.insert(0, '.'); sys.path.insert(0, 'workshop/rounds/147')
import toolsmith_t10d12 as t147
e141 = t147.e141
OUT = 'workshop/rounds/159/toolsmith_d7probe.jsonl'

if __name__ == '__main__':
    a = sys.argv[1:]
    if a[0] == 'diff':
        nm, side, D = a[1], a[2], int(a[3])
        on, off = (pickle.load(open(e141.fpath(12, nm, side, D, f), 'rb')) for f in ('on', 'off'))
        ko, kf = set(on['keys']), set(off['keys'])
        lost = kf - ko
        print(json.dumps(dict(name=nm, side=side, D=D, on=len(ko), off=len(kf), onOnly=len(ko - kf), offOnly=len(lost),
                              offOnlyCross=sum(1 for k in lost if not off['keys'][k][0]),
                              lnaOn=sorted(on['lnas']), lnaOff=sorted(off['lnas']))))
    else:
        nm, side, D, flag = a[0], a[1], int(a[2]), a[3]
        rec = t147.ball(12, nm, side, D, flag, log=False)
        with open(OUT, 'a') as f: f.write(json.dumps(rec) + '\n')
