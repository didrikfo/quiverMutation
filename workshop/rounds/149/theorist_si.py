"""Theorist, round 149 (T5 / H-023): the local condition S_i = 0 on gate-admitted steps.
Claim checked: the gate (procedure.isMutable) refuses every vertex on an oriented cycle (hasCycleUpstream counts the vertex
itself), hence on every admitted step e_i rad(Lambda) e_i = 0 and S_i = 0 for any ideal.  Control (power): E-369's cyclic
parent a: 0->1, b: 1->0, I = (aba, bab), i = 0, where J = 0 and S_0 = <ab> != 0 (E-369, machine-checked there): the gate must
refuse it, and admit it only with allowCycleAbove=True (the measuring switch).  Also: on the 16 rows of E-368 the gate admits
and the mutation vertex lies on no oriented cycle.
usage (repo root): timeout 10m .venv/bin/python -W ignore workshop/rounds/149/theorist_si.py"""
import sys
import networkx as nx
sys.path.insert(0, 'workshop/rounds/145')
from toolsmith_ownendt import R143
from quivermutation import procedure
Q = nx.MultiDiGraph(); Q.add_edge(0, 1, key=0); Q.add_edge(1, 0, key=0)
a, b = (0, 1, 0), (1, 0, 0)
I = [{(a, b, a): 1}, {(b, a, b): 1}]
print('cyclic control (J = 0, S_0 = <ab>): gate', procedure.isMutable(Q, I, 0),
      '| gate with allowCycleAbove=True', procedure.isMutable(Q, I, 0, allowCycleAbove=True))
bad = 0
for w in ('b', 'a'):
    for d, mv, A, k, ch in R143.steps(w):
        on_cycle = any(k in c for c in nx.simple_cycles(nx.DiGraph(A.quiver)))
        g = procedure.isMutable(A.quiver, procedure.relationsFrom(A), k)
        bad += (not g) or on_cycle
        print('%s%d %s gate %s  vertex on a cycle %s' % (w, d, mv, g, on_cycle))
print('rows with gate False or vertex on a cycle:', bad)
