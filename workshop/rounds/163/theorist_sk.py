"""Round 163 theorist: independent check of the certificates of theorist_cert.py.  The code is the REFEREE's (appendix of theorist.review.md),
sharing nothing with rounds/135 or theorist_cert.py: own nu (vertexwise minimal projective cover of complexes of injectives), Hom, cone, and iso
test (invertible diagonal blocks).  Mine: only the --Q switch (exact fractions, coefficients of f, g drawn from 1..10^6) and the run list.
usage (repo root): timeout 10m .venv/bin/python workshop/rounds/163/theorist_sk.py [--Q]"""
# independent certificate check: own nu (minimal projective cover of complexes of injectives, vertexwise), own Hom, own iso test (invertible diagonal blocks)
import sys, random, numpy as np
from fractions import Fraction as F
Q="--Q" in sys.argv; p=None if Q else 32003
DT=object if Q else np.int64
red=(lambda M:M) if Q else (lambda M:M%p)
inv=(lambda x:1/F(x)) if Q else (lambda x:pow(int(x),-1,p))
num=(lambda x:x) if Q else int
draw=(lambda rng:F(rng.randint(1,10**6))) if Q else (lambda rng:rng.randrange(p))
def rref(M):
    M=red(M.copy()); r=0; piv=[]
    for c in range(M.shape[1]):
        if r==M.shape[0]: break
        nz=np.nonzero(M[r:,c])[0]
        if not len(nz): continue
        i=r+nz[0]
        if i!=r: M[[r,i]]=M[[i,r]]
        M[r]=red(M[r]*inv(M[r,c]))
        o=np.nonzero(M[:,c])[0]; o=o[o!=r]
        if len(o): M[o]=red(M[o]-np.outer(M[o,c],M[r]))
        piv.append(c); r+=1
    return M[:r],piv
def ker(M):  # columns
    n=M.shape[1]; R,pv=rref(M); fr=[c for c in range(n) if c not in set(pv)]
    K=np.zeros((n,len(fr)),dtype=DT)
    for j,c in enumerate(fr):
        K[c,j]=1
        for i,q in enumerate(pv): K[q,j]=red(-R[i,c])
    return K
class A:
    def __init__(s,rel):
        s.n=len(rel)+2; s.ok=np.zeros((s.n+2,s.n+2),bool)
        R=[(i+1,i+1+int(c)) for i,c in enumerate(rel) if c!='0']
        for i in range(1,s.n+1):
            for j in range(i,s.n+1): s.ok[i,j]=not any(i<=a and b<=j for a,b in R)
# complex: (T,D) T[k]=list of vertices; D[k]=matrix T[k+1] x T[k]; map P_x->P_y exists iff ok[x,y]
def mat(X,k): 
    T,D=X; return D.get(k,np.zeros((len(T.get(k+1,[])),len(T.get(k,[]))),dtype=DT))
def nu(al,X):
    T,D=X; ok=al.ok; n=al.n
    if not T: return X
    lo,hi=min(T),max(T); PT={};PD={};PH={}; k=hi
    while True:
        P1=PT.get(k+1,[]);P2=PT.get(k+2,[]);M0=T.get(k,[]);M1=T.get(k+1,[]);Mm=T.get(k-1,[])
        if not P1 and k<lo: break
        big=np.zeros((len(P2)+len(M1),len(P1)+len(M0)),dtype=DT)
        if P1 and P2: big[:len(P2),:len(P1)]=PD[k+1]
        if P1 and M1: big[len(P2):,:len(P1)]=PH[k+1]
        if M0 and M1: big[len(P2):,len(P1):]=red(-mat(X,k))
        gens=[];prev=None
        for v in range(n,0,-1):
            sc=np.array([ok[v,x] for x in P1]+[ok[x,v] for x in M0],bool)
            sr=np.array([ok[v,x] for x in P2]+[ok[x,v] for x in M1],bool)
            idx=np.nonzero(sc)[0]; Z=np.zeros((len(sc),0),dtype=DT)
            if len(idx):
                K=ker(big[np.ix_(np.nonzero(sr)[0],idx)]); Z=np.zeros((len(sc),K.shape[1]),dtype=DT); Z[idx]=K
            im=np.zeros((len(sc),0),dtype=DT)
            if Mm and M0:
                c=[a for a,x in enumerate(Mm) if ok[x,v]]
                im=np.zeros((len(sc),len(c)),dtype=DT); im[len(P1):]=mat(X,k-1)[:,c]; im[~sc]=0
            if prev is not None: q=prev.copy(); q[~sc]=0; im=np.hstack([im,q])
            W=np.hstack([im,Z]); _,pv=rref(W)
            for c in pv:
                if c>=im.shape[1]: gens.append((v,W[:,c]))
            prev=Z
        if gens:
            PT[k]=[v for v,_ in gens]; G=np.array([g for _,g in gens]).T
            PD[k]=G[:len(P1)]; PH[k]=G[len(P1):]
        k-=1
        assert k>lo-200
    return (PT,{k:PD[k] for k in PT if k+1 in PT})
def shift(X,q): return ({k-q:t for k,t in X[0].items()},{k-q:(m if q%2==0 else red(-m)) for k,m in X[1].items()})
def hom(al,X,Z,rng):
    var=[(t,a,b) for t in X[0] for a,x in enumerate(X[0][t]) for b,y in enumerate(Z[0].get(t,[])) if al.ok[x,y]]
    ix={}; rows=[]
    def r(e): return ix.setdefault(e,len(ix))
    ent=[]
    for j,(t,a,b) in enumerate(var):
        if t+1 in Z[0]:
            for c in np.nonzero(mat(Z,t)[:,b])[0]:
                if al.ok[X[0][t][a],Z[0][t+1][c]]: ent.append((r((t,a,int(c))),j,num(mat(Z,t)[c,b])))
        if t-1 in X[0]:
            for e in np.nonzero(mat(X,t-1)[a])[0]:
                if al.ok[X[0][t-1][e],Z[0][t][b]]: ent.append((r((t-1,int(e),b)),j,-num(mat(X,t-1)[a,e])))
    M=np.zeros((len(ix),len(var)),dtype=DT)
    for i,j,c in ent: M[i,j]=red(M[i,j]+c)
    f={t:np.zeros((len(Z[0].get(t,[])),len(X[0][t])),dtype=DT) for t in X[0]}
    if var:
        K=ker(M)
        if K.shape[1]:
            v=red(K@np.array([draw(rng) for _ in range(K.shape[1])],dtype=DT))
            for (t,a,b),c in zip(var,v): f[t][b,a]=c
    return f
def cone(al,X,Z,f):
    T={};D={}
    for k in {t-1 for t in X[0]}|set(Z[0]): T[k]=X[0].get(k+1,[])+Z[0].get(k,[])
    for k in T:
        if k+1 in T:
            a=len(X[0].get(k+1,[]));c=len(X[0].get(k+2,[]))
            M=np.zeros((len(T[k+1]),len(T[k])),dtype=DT)
            M[:c,:a]=red(-mat(X,k+1)); M[c:,a:]=mat(Z,k)
            if a and k+1 in Z[0]: M[c:,:a]=f[k+1]
            D[k]=M
    ch=True
    while ch:
        ch=False
        for k in list(D):
            M=D[k]
            hit=next(((b,a) for b,a in zip(*np.nonzero(M)) if T[k+1][b]==T[k][a]),None)
            if hit is None: continue
            b,a=hit; ch=True; N=red(M-np.outer(red(M[:,a]*inv(M[b,a])),M[b]))
            for i,y in enumerate(T[k+1]):       # composites through zero paths vanish
                for j,x in enumerate(T[k]):
                    if not al.ok[x,y]: N[i,j]=0
            D[k]=np.delete(np.delete(N,b,0),a,1)
            if k-1 in D: D[k-1]=np.delete(D[k-1],a,0)
            if k+1 in D: D[k+1]=np.delete(D[k+1],b,1)
            T[k]=[x for i,x in enumerate(T[k]) if i!=a]; T[k+1]=[x for i,x in enumerate(T[k+1]) if i!=b]
    T={k:t for k,t in T.items() if t}
    return (T,{k:D[k] for k in T if k+1 in T})
def isiso(al,Y,C,rng):
    if {k:sorted(t) for k,t in Y[0].items()}!={k:sorted(t) for k,t in C[0].items()}: return False
    g=hom(al,Y,C,rng)
    for t in Y[0]:
        for v in set(Y[0][t]):
            a=[i for i,x in enumerate(Y[0][t]) if x==v]; b=[i for i,x in enumerate(C[0][t]) if x==v]
            if len(rref(g[t][np.ix_(b,a)])[1])<len(a): return False
    return True
def pw(al,X,k):
    for _ in range(k): X=nu(al,X)
    return X
def simple(al,i):
    # resolve S_i by the interval syzygies: S=[i,i]; kernel of P_y->[x,y] is [l(y),x-1]
    T={};D={};x,y,k=i,i,0
    while x<=y:
        T[k]=[y]
        if k<0: D[k]=np.array([[1]],dtype=DT)
        l=min(v for v in range(1,y+1) if al.ok[v,y]); x,y=l,x-1; k-=1
    return (T,D)
def run(rel,pq1,pq2,back=False):
    al=A(rel); rng=random.Random(7); bad=[]
    for i in range(1,al.n+1):
        S=simple(al,i); W=shift(pw(al,S,pq1[0]),-pq1[1])
        C=cone(al,S,W,hom(al,S,W,rng)) if back else cone(al,W,S,hom(al,W,S,rng))
        if C[0] and not isiso(al,shift(pw(al,C,pq2[0]),-pq2[1]),C,rng): bad.append(i)
    print("Q      " if Q else "F_%d"%p,rel,pq1,pq2,"S->" if back else "->S","%d/%d"%(al.n-len(bad),al.n),bad,flush=True)
if __name__=="__main__":
    L=[("555555555000",(5,6),(12,14)),("3333333333330",(16,18),(18,20)),("8888888000000",(9,10),(8,9)),("777777700000",(7,8),(9,10)),("77777777700000",(12,14),(7,8)),("666666666660000",(18,22),(4,5)),("0033440400",(5,6),(9,10)),("00334403330",(5,6),(7,8)),("0044055000",(5,6),(9,10)),("88888888000000",(12,14),(7,8))]
    if Q:   # table order and direction (N_16(7): S ->), then the wrong-pair control and N_16(8)
        for r,a,b in L[:9]: run(r,a,b,r==L[4][0])
        run("555555555000",(5,6),(9,10)); run(*L[9])
    else:
        for r,a,b in L:
            for bk in (False,True): run(r,a,b,bk); run(r,b,a,bk)
