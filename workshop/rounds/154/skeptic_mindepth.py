"""Skeptic, round 154 (response to referee, item 3; BFS adapted from the referee's mindepth.py): minimum depth of each
HIT child in its F ball (acyclic children, gate as in skeptic_hunt.py). usage (repo root):
  timeout 10m .venv/bin/python -W ignore workshop/rounds/154/skeptic_mindepth.py"""
import sys, warnings; warnings.simplefilter('ignore')
sys.path.insert(0,'workshop/rounds/154'); sys.path.insert(0,'workshop/rounds/153')
import networkx as nx
import skeptic_degen as D
from skeptic_degen import XB
from quivermutation import nakayama as nk, mutation
hits = {('11','303500030'):['F1F1F3F4','F1F1F4F3','F1F3F4F1','F4F4F8F9','F4F4F9F8','F4F8F9F4'],
 ('10','505'):['F3F3F5F6','F3F5F6F3'],('10','1664'):['F2F2F4F5','F2F2F5F4','F2F4F5F2'],
 ('10','2154'):['F1F1F3F4','F1F1F4F3','F1F3F4F1'],('10','3173'):['F1F1F5F6','F1F1F6F5'],
 ('10','3984'):['F3F3F6F7','F3F3F7F6'],('11','6656'):['F2F2F6F7','F2F2F7F6'],('11','12694'):['F4F4F7F8','F4F4F8F7']}
for (n,li),mvs in hits.items():
    A0 = nk.LinearNakayamaAlgebra.fromClassName(li) if len(li)>6 else nk.LinearNakayamaAlgebra.allOfLength(int(n))[int(li)]
    # BFS: min depth of each child key (acyclic children, gate)
    first = {}; level=[(A0,[])]; seen={XB.key_of(A0)}
    for d in range(1,5):
        nxt=[]
        for A,mv in level:
            for k in sorted(A.quiver.nodes):
                if not mutation.mutationIsPossibleAtVertex(A,k): continue
                ch = XB.J.child_of(A,k)
                if ch is None: continue
                kc = XB.key_of(ch)
                if nx.is_directed_acyclic_graph(ch.quiver) and kc not in first: first[kc]=(d,mv+[k])
                if kc not in seen: seen.add(kc); nxt.append((ch,mv+[k]))
        level=nxt
    for m in mvs:
        A=A0; ks=[int(x) for x in m.split('F')[1:]]
        for k in ks: A=XB.J.child_of(A,k)
        print(n,li,m,'min depth',first.get(XB.key_of(A)), flush=True)
