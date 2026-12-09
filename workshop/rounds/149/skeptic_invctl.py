"""Skeptic, round 149: positive control for skeptic_ball2.invariants on the two J != 0 steps of E-357 (b6 F7, a6 F8,
n = 11; E-318 says a gate-admitted J != 0 step can change SNF(C + C^T)).  usage: .venv/bin/python -W ignore
workshop/rounds/149/skeptic_invctl.py"""
import sys
sys.path.insert(0, 'workshop/rounds/145'); sys.path.insert(0, 'workshop/rounds/149')
from toolsmith_ownendt import E, H, R143, own_cartan
import skeptic_ball2 as B
for w in ('b', 'a'):
    for d, mv, A, k, ch in R143.steps(w):
        nodes = E.child_data(ch)[0]
        ip, ic = B.invariants(own_cartan(A), nodes), B.invariants(own_cartan(ch), nodes)
        print(w, d, mv, 'J', H.own_verdict(A, k)['own_Hm1'], 'coxeter', 'same' if ip[0] == ic[0] else 'DIFF', 'SNF', ip[1], ic[1], 'same' if ip[1] == ic[1] else 'DIFF', flush=True)
