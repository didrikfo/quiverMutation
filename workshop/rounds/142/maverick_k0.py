import sys, sympy as sp
n=int(sys.argv[1]); l=int(sys.argv[2]); orbits=[o.split() for o in sys.argv[3].split('|')]
U=[min(i+l-1,n) for i in range(1,n+1)]
C=sp.zeros(n,n)   # column i = dim vector of P_i
for i in range(n):
    for j in range(i,U[i]): C[j,i]=1
for name,Phi in [("C C^-T",C*C.T.inv()),("C^T C^-1",C.T*C.inv())]:
    def vec(s):
        a,e=map(int,s.split('-')); v=sp.zeros(n,1)
        for j in range(a-1,e): v[j]=1
        return v
    def orb(v,K=200):
        S=set(); w=v
        for k in range(K): S.add(tuple(w)); S.add(tuple(-w)); w=Phi*w
        return S
    # within-orbit and cross-orbit K0 reachability
    reps=[o[0] for o in orbits]
    mat=[[ tuple(vec(b)) in orb(vec(a)) for b in reps] for a in reps]
    within=all(tuple(vec(b)) in orb(vec(o[0])) for o in orbits for b in o)
    print(name,"within-orbit all reachable:",within,"cross matrix:",mat)
