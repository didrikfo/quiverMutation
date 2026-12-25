# Review of workshop/rounds/163/theorist.md

referee: skeptic · round: 163
verdict: minor revision

The theorem and all nine certificates hold. An independent nu code reproduces them, and they also hold exactly over Q. The required items correct three sentences that claim more than is shown, and one that claims less.

## Reproduction

- `theorist_all.sh`, full run (with my own jobs running alongside): same as `theorist_cert.out` on all 88 lines, apart from the times in seconds.
- `theorist_check.py` at N_14(5) and 0033440400 (order in the table), `theorist_noci.py` at N_17(6): same output.

**The one-nu-code risk (weakest step i).** I wrote a second implementation sharing no code with rounds/135 or `theorist_cert.py` (appendix). nu is a minimal projective cover of the complex of injectives, computed vertex by vertex. Hom and cone are my own. The isomorphism test is different: the diagonal blocks of g must be invertible, instead of cone(g) = 0.
- Over F_32003, all nine LNAs, both orders, both directions (36 runs), plus N_16(8) (4 runs): every count **and every list of failing simples** equals the author's. N_16(8) gives 0/16 four times (the author ran two of these).
- Theorem C's constants, recomputed at the eight LNAs in the table: identical. At N_15(3), "not computed" in the table, I get c_lo = -71/9, c_hi = 80/9 (seen for k <= 30: -63/8, 80/9).
- Hom^1 groups for the lift: zero and nonzero at the same simples with the same dimensions, for the table's order.
- Corollary N: the same 10 simples of N_16(7) and the same 8 of N_17(6) are excluded.

**Characteristic 0, the case left open.** The same code over Q (exact fractions, random integer coefficients) certifies 14/14, 15/15, 15/15, 14/14, 16/16, 17/17, 12/12, 13/13, 12/12 in the table's order and direction. This includes 0033440400, 00334403330 and 0044055000, where the author calls the lift undecided. Control over Q: N_14(5) with the wrong pair (5,6), (9,10) gives 2/14, as over F_P.

## True?

**Theorem C: yes.** I checked parts 1 to 4 line by line, including the signs of e and g in both directions and both orders of s1, s2, and the shift (s - s1) p1 j in part 3. Lemma O is used within its scope. I found no gap.

**Corollary N: yes, for the Serre functor (1)[1], given (G) and Lemma B.** Two sentences around it go too far:
- "So the operator-ring route really is closed at these two." What is excluded is a graded R with R_0 = k and Serre functor (1)[1]. Other Gorenstein parameters, other dimensions, finer gradings and noncommutative R are not touched. The author's own *Next* asks which ring has operators id -> nu^{12}[-14] and nu^7[-8] at N_16(7), so the route is not closed.
- The Hom vanishing is computed at P only and passes to characteristic 0. It says nothing about F_2 or F_3. No field is stated.

**End law: overstated.** "Both halves of E-375's end law are proved at the six." E-375's law is the exact eventual increment, smax(k + p_f) - smax(k) = q_f. E-393 lists that under *Not claimed*. What now follows is the bounded-offset form, with the lower half only for objects having Hom^* != 0 to both slopes (Lemma W).

## New?

Yes. Grepped `research/` for certificate, slope, third slope, aisle, operator ring.
- E-408 has the certificate at K0 only and says no Hom or cone was computed.
- E-399 has the N_14(5) offset under (G) and LMR Conj 5.7, and leaves the six open.
- E-393 leaves the upper half open, and its submission says a third slope is not excluded.
- E-406 says the operator-ring route is not excluded at the six; Corollary N narrows that at two of them.

The prior-record section is accurate.

## Evidenced?

Yes. Ranges, primes, directions and failures are stated specifically. The *Power* line holds: the zero map and the wrong pairs give 2/14, and N_16(8) gives 0/16, the last also in my code. A YES is exact, so the random choice of f and g cannot produce a false one.

## Scope

- The title's "excludes any nu-periodic object of a third slope" has no field. With the Q run it can stand for characteristic 0 and F_P at all nine.
- This does not settle H-033. It bounds the slopes, not the number of families, as the author says.

## Required for acceptance

1. Replace "the operator-ring route really is closed at these two" by: "no graded Gorenstein R with R_0 = k and Serre functor (1)[1] is a model at these two". State the fields for Corollary N (characteristic 0 and F_P).
2. Replace "both halves of E-375's end law are proved" by the bounded-offset form, for objects with Hom^* != 0 to both slopes. Say that E-375's exact increments stay unproved.
3. Update the characteristic-0 statements (scope, *Characteristic 0*) and weakest step (i): the certificate holds over Q at all nine, and a second nu code agrees. Cite this review, or rerun the appendix. The first *Next* item (toolsmith) is then done.

Optional: add the N_15(3) constants to the table.

## Appendix: the referee's code

Save as `sk.py`. `python sk.py` runs the 40 F_32003 rows in about 30 s. For Q, replace `% p` by the identity, inverses by `1/Fraction(x)`, `int64` by `object`, and draw coefficients from 1..10^6; each LNA then takes seconds to a few minutes.

```python
# independent certificate check: own nu (minimal projective cover of complexes of injectives, vertexwise), own Hom, own iso test (invertible diagonal blocks)
import sys, random, numpy as np
from fractions import Fraction as F
p=32003
def rref(M):
    M=M.copy()%p; r=0; piv=[]
    for c in range(M.shape[1]):
        if r==M.shape[0]: break
        nz=np.nonzero(M[r:,c])[0]
        if not len(nz): continue
        i=r+nz[0]
        if i!=r: M[[r,i]]=M[[i,r]]
        M[r]=M[r]*pow(int(M[r,c]),-1,p)%p
        o=np.nonzero(M[:,c])[0]; o=o[o!=r]
        if len(o): M[o]=(M[o]-np.outer(M[o,c],M[r]))%p
        piv.append(c); r+=1
    return M[:r],piv
def ker(M):  # columns
    n=M.shape[1]; R,pv=rref(M); fr=[c for c in range(n) if c not in set(pv)]
    K=np.zeros((n,len(fr)),dtype=np.int64)
    for j,c in enumerate(fr):
        K[c,j]=1
        for i,q in enumerate(pv): K[q,j]=-R[i,c]%p
    return K
class A:
    def __init__(s,rel):
        s.n=len(rel)+2; s.ok=np.zeros((s.n+2,s.n+2),bool)
        R=[(i+1,i+1+int(c)) for i,c in enumerate(rel) if c!='0']
        for i in range(1,s.n+1):
            for j in range(i,s.n+1): s.ok[i,j]=not any(i<=a and b<=j for a,b in R)
# complex: (T,D) T[k]=list of vertices; D[k]=matrix T[k+1] x T[k]; map P_x->P_y exists iff ok[x,y]
def mat(X,k): 
    T,D=X; return D.get(k,np.zeros((len(T.get(k+1,[])),len(T.get(k,[]))),dtype=np.int64))
def nu(al,X):
    T,D=X; ok=al.ok; n=al.n
    if not T: return X
    lo,hi=min(T),max(T); PT={};PD={};PH={}; k=hi
    while True:
        P1=PT.get(k+1,[]);P2=PT.get(k+2,[]);M0=T.get(k,[]);M1=T.get(k+1,[]);Mm=T.get(k-1,[])
        if not P1 and k<lo: break
        big=np.zeros((len(P2)+len(M1),len(P1)+len(M0)),dtype=np.int64)
        if P1 and P2: big[:len(P2),:len(P1)]=PD[k+1]
        if P1 and M1: big[len(P2):,:len(P1)]=PH[k+1]
        if M0 and M1: big[len(P2):,len(P1):]=-mat(X,k)%p
        gens=[];prev=None
        for v in range(n,0,-1):
            sc=np.array([ok[v,x] for x in P1]+[ok[x,v] for x in M0],bool)
            sr=np.array([ok[v,x] for x in P2]+[ok[x,v] for x in M1],bool)
            idx=np.nonzero(sc)[0]; Z=np.zeros((len(sc),0),dtype=np.int64)
            if len(idx):
                K=ker(big[np.ix_(np.nonzero(sr)[0],idx)]); Z=np.zeros((len(sc),K.shape[1]),dtype=np.int64); Z[idx]=K
            im=np.zeros((len(sc),0),dtype=np.int64)
            if Mm and M0:
                c=[a for a,x in enumerate(Mm) if ok[x,v]]
                im=np.zeros((len(sc),len(c)),dtype=np.int64); im[len(P1):]=mat(X,k-1)[:,c]; im[~sc]=0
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
def shift(X,q): return ({k-q:t for k,t in X[0].items()},{k-q:(m if q%2==0 else -m%p) for k,m in X[1].items()})
def hom(al,X,Z,rng):
    var=[(t,a,b) for t in X[0] for a,x in enumerate(X[0][t]) for b,y in enumerate(Z[0].get(t,[])) if al.ok[x,y]]
    ix={}; rows=[]
    def r(e): return ix.setdefault(e,len(ix))
    ent=[]
    for j,(t,a,b) in enumerate(var):
        if t+1 in Z[0]:
            for c in np.nonzero(mat(Z,t)[:,b])[0]:
                if al.ok[X[0][t][a],Z[0][t+1][c]]: ent.append((r((t,a,int(c))),j,int(mat(Z,t)[c,b])))
        if t-1 in X[0]:
            for e in np.nonzero(mat(X,t-1)[a])[0]:
                if al.ok[X[0][t-1][e],Z[0][t][b]]: ent.append((r((t-1,int(e),b)),j,-int(mat(X,t-1)[a,e])))
    M=np.zeros((len(ix),len(var)),dtype=np.int64)
    for i,j,c in ent: M[i,j]=(M[i,j]+c)%p
    f={t:np.zeros((len(Z[0].get(t,[])),len(X[0][t])),dtype=np.int64) for t in X[0]}
    if var:
        K=ker(M)
        if K.shape[1]:
            v=K@np.array([rng.randrange(p) for _ in range(K.shape[1])])%p
            for (t,a,b),c in zip(var,v): f[t][b,a]=c
    return f
def cone(al,X,Z,f):
    T={};D={}
    for k in {t-1 for t in X[0]}|set(Z[0]): T[k]=X[0].get(k+1,[])+Z[0].get(k,[])
    for k in T:
        if k+1 in T:
            a=len(X[0].get(k+1,[]));c=len(X[0].get(k+2,[]))
            M=np.zeros((len(T[k+1]),len(T[k])),dtype=np.int64)
            M[:c,:a]=-mat(X,k+1)%p; M[c:,a:]=mat(Z,k)
            if a and k+1 in Z[0]: M[c:,:a]=f[k+1]
            D[k]=M
    ch=True
    while ch:
        ch=False
        for k in list(D):
            M=D[k]
            hit=next(((b,a) for b,a in zip(*np.nonzero(M)) if T[k+1][b]==T[k][a]),None)
            if hit is None: continue
            b,a=hit; ch=True; N=(M-np.outer(M[:,a]*pow(int(M[b,a]),-1,p)%p,M[b]))%p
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
        if k<0: D[k]=np.array([[1]],dtype=np.int64)
        l=min(v for v in range(1,y+1) if al.ok[v,y]); x,y=l,x-1; k-=1
    return (T,D)
def run(rel,pq1,pq2,back=False):
    al=A(rel); rng=random.Random(7); bad=[]
    for i in range(1,al.n+1):
        S=simple(al,i); W=shift(pw(al,S,pq1[0]),-pq1[1])
        C=cone(al,S,W,hom(al,S,W,rng)) if back else cone(al,W,S,hom(al,W,S,rng))
        if C[0] and not isiso(al,shift(pw(al,C,pq2[0]),-pq2[1]),C,rng): bad.append(i)
    print(rel,pq1,pq2,"S->" if back else "->S","%d/%d"%(al.n-len(bad),al.n),bad,flush=True)
if __name__=="__main__":
    L=[("555555555000",(5,6),(12,14)),("3333333333330",(16,18),(18,20)),("8888888000000",(9,10),(8,9)),("777777700000",(7,8),(9,10)),("77777777700000",(12,14),(7,8)),("666666666660000",(18,22),(4,5)),("0033440400",(5,6),(9,10)),("00334403330",(5,6),(7,8)),("0044055000",(5,6),(9,10)),("88888888000000",(12,14),(7,8))]
    for r,a,b in L:
        for bk in (False,True): run(r,a,b,bk); run(r,b,a,bk)
```
