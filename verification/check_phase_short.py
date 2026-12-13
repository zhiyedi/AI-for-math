"""Exact verification of the five-axis inequalities. Only Python's standard library is used."""
from itertools import combinations_with_replacement as cr, product
from fractions import Fraction as F
from math import comb, lcm, prod
from pathlib import Path
from collections import Counter
import json

seen = Counter()

def require(value, msg):
    if not value:
        raise ValueError(msg)

# A dictionary key (p,q) represents conjugate(X^p) X^q. Words are sorted tuples.
def word(a,b):
    return tuple(sorted(a+b))

class Poly(dict):
    def __add__(x, y):
        z = Poly(x)
        for k,v in atom(y).items():
            z[k] = z.get(k,0)+v
        return z
    __radd__ = __add__
    def __mul__(x, y):
        if not isinstance(y, Poly):
            return Poly({k:v*y for k,v in x.items() if v and y})
        z = Poly()
        for (a,b),t in x.items():
            if not t: continue
            for (p,q),v in y.items():
                if not v: continue
                key = (word(a,p), word(b,q))
                z[key] = z.get(key,0) + t*v
        return z
    __rmul__ = __mul__
    def __neg__(x):
        return x*(-1)
    def __sub__(x,y):
        return x+(-y)
    def __rsub__(x,y):
        return -x+y
    def bar(x):
        return Poly({(q,p):v for (p,q),v in x.items()})
    def real(x):
        return (x+x.bar())*F(1,2)

def atom(x):
    return x if isinstance(x,Poly) else Poly({((),()):x})

def mat(f):
    return [[f(i,j) for j in range(3)] for i in range(3)]

def conj(A):
    return mat(lambda i,j:A[i][j].bar())

def mul(A,B):
    return mat(lambda i,j:sum(A[i][k]*B[k][j] for k in range(3)))

def cof(A):
    return mat(lambda i,j:A[i-2][j-2]*A[i-1][j-1]-A[i-2][j-1]*A[i-1][j-2])

def det(A):
    N = cof(A)
    return sum(A[0][j]*N[0][j] for j in range(3))

def norm(A,rows=3):
    return sum(x*x.bar() for row in A[:rows] for x in row)

x,y,z,w,u,v = [Poly({((),(i,)):1}) for i in range(6)]
W = [[x,z,u],[z,y,v],[u,v,w]]
N = cof(W)
P = mul(W,conj(W))
B = mat(lambda i,j: int(i==j)-P[i][j])
rho = det(B)
K = conj(B)
D = conj(cof(B))  # adjugate of Hermitian B
Y = mul(D,W)
dW = det(W)
C = mat(lambda i,j: N[i][j]-dW*W[i][j].bar())
WOP=w*w.bar()+u*u.bar()+v*v.bar()

def five(b,c,weight,theta,nu,alpha):
    # Numerators in (S1) after multiplication by rho.
    a = (1,b,c)
    L = mat(lambda i,j:a[i]*W[i][j])
    U = mat(lambda i,j:L[i][j]+N[i][j]*a[j])
    H, Z = [], []
    for i in range(3):
        j,k = i-2,i-1
        gam = sum(U[p][i].bar()*K[p][q]*U[q][i] for p in range(3) for q in range(3))
        H.append((a[i]**2-a[j]**2-a[k]**2)*rho + gam
              +(a[i]**2-a[k]**2)*(D[j][j]-rho)+(a[i]**2-a[j]**2)*(D[k][k]-rho))
        J = sum(L[p][i].bar()*C[p][q]*L[q][i].bar() for p in range(3) for q in range(3))
        I = (Y[j][j]*a[k]**2*W[k][k].bar()+Y[k][k]*a[j]**2*W[j][j].bar()
             -2*a[j]*a[k]*Y[j][k]*W[j][k].bar())
        L1 = a[i]*sum(K[i][p]*(U[p][i]+L[p][i]) for p in range(3))
        Z.append(2*a[j]*a[k]*rho+(I+J+L1).real())
    return weight*(H[0]+H[1])+theta*(Z[0]+Z[1])+nu*(H[2]+Z[2])+alpha*H[0]

def parity(p):
    s = 0
    for j in p: s ^= (0,0,3,0,1,2)[j]
    return s

def basis(d):
    return sorted((p for i in range(d+1) for p in cr(range(6),i)), key=parity)

def inverse(A):
    n = len(A)
    M = [list(row)+[F(i==j) for j in range(n)] for i,row in enumerate(A)]
    for k in range(n):
        j = next(i for i in range(k,n) if M[i][k])
        M[k], M[j] = M[j], M[k]
        M[k] = [v/M[k][k] for v in M[k]]
        for j in range(n):
            if j!=k:
                M[j] = [a-M[j][k]*b for a,b in zip(M[j],M[k])]
    return [row[n:] for row in M]

def pd(M):
    # Fraction-free symmetric elimination. Pivots are successive leading minors.
    n = len(M)
    d = lcm(*(v.denominator for row in M for v in row))
    A = [[v.numerator*(d//v.denominator) for v in row] for row in M]
    prev = 1
    for k in range(n):
        t = A[k][k]
        require(t>0, f"nonpositive pivot at {k} in order {n}")
        for i in range(k+1,n):
            for j in range(i,n):
                z,r = divmod(t*A[i][j]-A[k][i]*A[k][j],prev)
                require(r==0, "nonexact Bareiss division")
                A[i][j] = z
        prev = t

def verify_matrix(P,d,tag):
    for (p,q),v in P.items():
        if v:
            require(len(p)<=d and len(q)<=d, "degree")
            require(v==P.get((q,p),0) and parity(p)==parity(q), "sign or symmetry")
    for j in range(4):
        words = [p for p in basis(d) if parity(p)==j]
        pd([[P.get((p,q),0) for q in words] for p in words])
        seen[tag,len(words)] += 1

def form(M,Z):
    return sum(Z[i].bar()*Z[j]*M[i][j] for i in range(len(Z)) for j in range(len(Z)))

# The declared ranges and all scalar multipliers of the domain.
S,T = F('.8625'), F('.2')
LIMITS = [(F('.85'),T,T),(S,T,F('.15'))]
MASS, COF = F('.80641'), F('.0594')
BOUND, DET = F('.038'), F('.01947')
CUTS = [8, 45, 100]
PHASE = [True, True]
TYPE = [0, 0]
SCALE = 10000000000

def constraints():
    for s,t,r in LIMITS:
        X,Y,Z=s*s,t*t,r*r
        require(s<=S and t<=T,"cap")
        require(X+Y+Z<=MASS and X*Y+Y*Z+X*Z<=COF,"sums")
        require(X*Y*Z<=DET*(X*Y+Y*Z+X*Z),"det")
    require(S*S*T*T<=BOUND*(S*S+T*T),"compression")
    return [MASS-norm(W),COF-norm(N),S*S-WOP,
            BOUND*norm(W,2)-sum(x*x.bar() for x in N[2]),
            DET*norm(N)-dW*dW.bar()]

def mono(p):
    return Poly({((),p):1})

def groups():
    caps=constraints()
    for c,L in zip(caps,[basis(2),basis(1),[(),(3,),(3,3)],basis(1),[()]]):
        for j in range(4):
            Q=[mono(p) for p in L if parity(p)==j]
            if Q: yield c,Q
    blocks=[[] for i in range(8)]
    def add(g,j,odd=True):
        blocks[2*j].append(g.real())
        if odd: blocks[2*j+1].append((g-g.bar())*F(1,2))
    add(atom(1),0,False)
    for i in range(6):
        add(mono((i,)),parity((i,)))
    for i,j in cr(range(6),2):
        add(mono((i,)).bar()*mono((j,)),parity((i,j)),i!=j)
    for Q in blocks:
        if Q: yield atom(1),Q

def box_poly(t,q,theta,nu,alpha,gamma):
    # (a,1,t) = a*(1,1/a,t/a).
    a=1+q*t
    H=a*a*five(1/a,t/a,1,theta,nu,alpha)
    U=sum((W[i][j]+N[i][j])*(W[i][j]+N[i][j]).bar() for i in range(2) for j in range(2))
    L=sum(P[i][2]*P[i][2].bar() for i in range(2))
    J=(1-w*w.bar())*(2*t*t-(1-t*t)*norm(W,2))-(1-t*t)*L-U
    return H-gamma*(1+w)*(1+w.bar())*J

def bern(u,d):
    return [comb(d,i)*u**i*(1-u)**(d-i) for i in range(d+1)]

def basis_at(x,y,d):
    return [i*j for i in bern(x,d) for j in bern(y,d)]

nodes=list(product([F(i,3) for i in range(4)],repeat=2))
inv=inverse([basis_at(x,y,3) for x,y in nodes])

def check_cell(index,record):
    lo,hi=[F(c,100) for c in CUTS[index:index+2]]
    phase=PHASE[index]
    it=iter(record)
    def scalar():
        return F(next(it),SCALE)
    weights=[]
    for corner in range(4):
        theta,nu,alpha=scalar(),scalar(),scalar()
        gamma=scalar() if phase else F(0)
        require(0<=theta<=1 and min(nu,alpha,gamma)>=0,"weights")
        weights.append((theta,nu,alpha,gamma))
    vals=[]
    for xx,yy in nodes:
        q=F(21,50)*xx
        t=lo+(hi-lo)*yy
        J=basis_at(xx,yy,1)
        z=[sum(i*j for i,j in zip(J,col)) for col in zip(*weights)]
        vals.append(box_poly(t,q,*z))
    allgroups=list(groups())
    for row in inv:
        H=sum(c*v for c,v in zip(row,vals))
        for f,L in allgroups:
            d=len(L)
            Z=[[0]*d for i in range(d)]
            for i in range(d):
                for j in range(i+1):
                    Z[i][j]=Z[j][i]=scalar()
            pd(Z)
            seen['multiplier',d]+=1
            H-=f*form(Z,L)
        verify_matrix(H,3,'residual')
    require(next(it,None) is None,"unused data")

def main():
    A=json.loads(Path(__file__).with_name('phase_short.json').read_text('utf8'))
    require(len(A)==len(CUTS)-1==len(PHASE),"cell count")
    for i,row in enumerate(A):
        check_cell(i,row)
        print("certified",CUTS[i],CUTS[i+1],flush=True)
    print("positive definite blocks",dict(seen))
    print("PASS",sum(seen.values()),"blocks, largest order",max(i for k,i in seen))

if __name__=="__main__":
    main()
