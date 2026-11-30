"""Summarise experimentalist_h032.py ball JSON lines: usage  .venv/bin/python workshop/rounds/141/experimentalist_sum.py FILE..."""
import sys, json, collections
R = [json.loads(l) for f in sys.argv[1:] for l in open(f) if l.startswith('{"n"')]
by = collections.defaultdict(list)
for r in R: by[(r['n'], r['D'], r['flag'])].append(r)
for k, v in sorted(by.items()):
    print('n=%d D=%d %s: balls %d, secs sum %.0f max %.1f, nodes sum %d max %d, cross %d, nonTiltingCalls %d, noKey %d, md5 %s'
          % (k + (len(v), sum(r['secs'] for r in v), max(r['secs'] for r in v), sum(r['nodes'] for r in v), max(r['nodes'] for r in v),
             sum(r['cross'] for r in v), sum(r['nonTiltingCalls'] for r in v), sum(r['noKey'] for r in v), sorted({r['md5'] for r in v}))))
