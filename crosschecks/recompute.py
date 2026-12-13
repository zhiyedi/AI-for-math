"""Full Ricci contraction and exact rational definiteness checks for seven metrics.
Use Python 3.10+ with NumPy and assertions enabled. Input parameters are the
integer entries of the tables in Complex_Simple_Ricci.tex. The program does
not call a solver or perform floating point eigenvalue tests.
"""
import numpy as np
if not __debug__:
    raise SystemExit("Run without -O.")
from fractions import Fraction as F
from itertools import combinations
from collections import defaultdict

def pairs(n): return list(combinations(range(n),2))
def Id(n): return np.eye(n,dtype=np.int64)
def edge(n,i,j,s):
    E=Id(n)*0
    E[i,j],E[j,i]=1,s
    return E
def sl():
    return [np.diag([1,-1,0]),np.diag([1,1,-2])]+[edge(3,i,j,t) for i,j in pairs(3) for t in [-1,1]]
def G(A,x,u):
    def X(v):
        a,b,c=v
        return np.array([[0,-c,b],[c,0,-a],[-b,a,0]])
    return np.block([[np.zeros((1,1),dtype=int),-2*u[None,:],-2*x[None,:]],[x[:,None],A,X(u)],[u[:,None],X(x),-A.T]])
def cases():
    yield 'A2',sl(),[-1,-1]+[1,-1]*3, [60,6,60,5,34,41,47,46],[63,81,63,1,57,58,51,40]
    for n,p,m in [(5,[20,77,76,160,76,53,156,20,114,117],[3,91,57,173,93,91,177,26,207,203]),(7,[3,10,18,20,13,9,14,20,21,8,14,7,14,20,7,5,21,16,21,20,21],[20,33,27,25,6,36,28,26,25,1,29,21,8,22,36,1,25,28,25,24,22])]:
        yield 'B'+str(n//2),[edge(n,i,j,-1) for i,j in pairs(n)],[1]*len(p),p,m
    for n in [3,4,5]:
        basis=[np.kron(edge(n,i,j,-1),Id(2)) for i,j in pairs(n)]
        ix=[0]*len(basis)
        for a,L in enumerate([edge(2,0,1,-1),np.diag([1,-1]),edge(2,0,1,1)]):
            basis+=[np.kron(Id(n),L)]+[np.kron(np.diag([1]*r+[-r]+[0]*(n-r-1)),L) for r in range(1,n)]+[np.kron(edge(n,i,j,1),L) for i,j in pairs(n)]
            ix+=[1+3*a]+[2+3*a]*(n-1)+[3+3*a]*len(pairs(n))
        yield 'C'+str(n),basis,[1 if x<4 else -1 for x in ix],[ [29,17,17,27,5,6,30,17,10,28][x] for x in ix],[[38,8,20,43,40,1,37,22,22,42][x] for x in ix]
    z=0*Id(3)[0]
    yield 'G2',[G(A,z,z) for A in sl()]+[G(Id(3)*0,v,t*v) for v in Id(3) for t in (1,-1)],[-1,-1]+[1,-1]*6,[3,3]+[25]*6+[18,14]*3,[1,1]+[29]*6+[20,27]*3

def verify(name,B,s,p,m):
    n=len(B)
    assert len(s)==len(p)==len(m)==n
    # Orthogonality in the auxiliary Frobenius product, used only to expand brackets.
    A=np.stack(B).reshape(n,-1)
    norms=np.diag(A@A.T)
    assert np.all(A@A.T==np.diag(norms)) and min(norms)>0
    q=[-e*int((b@b).trace())//(2 if name=='G2' else 1) for b,e in zip(B,s)]
    assert min(q)>0
    D=[q[i]*(p if a*s[i]==1 else m)[i] for a in [1,-1] for i in range(n)]
    # bracket of real and imaginary basis vectors
    c={}
    for i,j in pairs(n):
        w=(B[i]@B[j]-B[j]@B[i]).flatten()
        u=A@w
        t={k:F(int(u[k]),int(norms[k])) for k in range(n) if u[k]}
        assert all(sum(v*int(A[k,h]) for k,v in t.items())==int(w[h]) for h in range(len(w)))
        for l in [0,1]:
            for r in [0,1]:
                for k,v in t.items():
                    assert s[k]==s[i]*s[j]
                    a,b,d=i+n*l,j+n*r,k+n*(l^r)
                    c[a,b,d]=v*(-1 if l*r else 1)
                    c[b,a,d]=-c[a,b,d]
    # Full Ricci by contraction, no assumption of diagonal Ricci
    byik=defaultdict(dict); byij=defaultdict(dict)
    for (a,i,k),v in c.items():
        byik[i,k][a]=v
        byij[a,i][k]=v
    assert all(sum(c.get((a,i,i),0) for i in range(2*n))==0 for a in range(2*n))
    R=defaultdict(F)
    for (i,k),vs in byik.items():
        for a,v in vs.items():
            for b,w in vs.items(): R[a,b]-=v*w*D[k]/(2*D[i])
            for b,w in byik.get((k,i),{}).items(): R[a,b]-=v*w/2
    for (i,j),vs in byij.items():
        for a,v in vs.items():
            for b,w in vs.items(): R[a,b]+=v*w*D[a]*D[b]/(4*D[i]*D[j])
    assert all(x==R.get((b,a),0) for (a,b),x in R.items())
    # Exact positive pivots for -Ric-epsilon*g, a different test from weighted diagonal dominance
    def pos(E):
        C={(a,b):-v for (a,b),v in R.items() if a<=b and v}
        for i in range(2*n):
            pivot=C.get((i,i),0)-E*D[i]
            if pivot<=0:return False
            nz=[j for j in range(i+1,2*n) if C.get((i,j),0)]
            for j in nz:
                for k in nz:
                    if j<=k:C[j,k]=C.get((j,k),0)-C[i,j]*C[i,k]/pivot
        return True
    assert pos(F(1,100000))
    lo,hi=0,10**10
    assert not pos(F(hi,10**10))
    while hi-lo>1:
        mid=(lo+hi)//2
        if pos(F(mid,10**10)):lo=mid
        else:hi=mid
    assert pos(F(lo,10**10)) and not pos(F(hi,10**10))
    print(name,2*n,'PASS',lo,'< 10^10 * (-lambda_max) <=',hi,flush=True)
if __name__=='__main__':
    for case in cases():verify(*case)
