"""Independent endpoint check for the rank-one argument. Requires Python >=3.10.
The two integer witness files come from Complex_Simple_Ricci.tex. No manuscript
program is executed. Only finite endpoint claims are tested here.
"""
from fractions import Fraction as R
from collections import defaultdict
from itertools import product,combinations_with_replacement as cr
from pathlib import Path
from hashlib import sha256
import json
if not __debug__:
    raise SystemExit('Run without -O.')
def read(name, sha):
    raw=(Path(__file__).resolve().parents[1]/'verification'/name).read_text(encoding='ascii')
    assert sha256(raw.encode('ascii')).hexdigest()==sha
    return json.loads(raw)

def regions(k):
    table=[(50,85,50,70,0,40),(50,85,50,70,40,70),(70,90,70,80,0,55),
           (55,85,35,50,0,25),(55,85,35,50,25,50),(75,85,20,35,0,35),
           (85,90,20,30,0,30),(85,95,30,45,0,45),(85,95,45,65,0,65),(85,97,65,74,0,74)]
    a,b,c,d,e,f=table[k-1]
    if k==2:
        P=[(40,50,50),(70,70,70),(40,85,50),(70,85,70),(40,85,70),(50,50,50),(50,85,50)]
        return P,[(P[5],P[1]),(P[6],P[3])]
    if k<4:return [(r,s,t) for r in (e,f) for s,t in ((a,a),(b,c),(b,d))],[]
    if k==4:return list(product((a,b),(c,d),(f,))),[]
    return [(s,t,t if top else e) for s,top,t in product((a,b),(0,1),(c,d))],[((s,c,c),(s,d,d)) for s in (a,b)]

# Build the real structure tensor from A(e_j) applied to the complex cross product.
# A Gaussian integer is a pair (real,imaginary), with multiplication by i being (-y,x).
V=range(6)
T=range(12)
def rotate(x,y,n):
    for _ in range(n): x,y=-y,x
    return x,y
def bracket():
    B=defaultdict(dict)
    for h in T:
        z=[int(h%6==i) for i in V]
        A=[[z[0],z[1],z[2]],[z[1],z[3]+z[5],z[4]],[z[2],z[4],z[3]-z[5]]]
        for i,j in product(V,repeat=2):
            if i%3==j%3: continue
            col=3-i%3-j%3
            sign=1 if (j-i)%3==1 else -1
            for w in range(3):
                v=rotate(sign*A[w][col],0,i//3+j//3+h//6)
                for t,c in enumerate(v):
                    if c: B[i,j,w+3*t][h]=c
    return B
B=bracket()
labels=[0,3,5,0,6,0,8,11,13,8,14,8]
Y=[1,2,4,9,10,12]
def blocks(l):
    return [[i for i in range(len(l)) if l[i]==b] for b in sorted(set(l))]
XX=list(cr(T,2))
Mparts=blocks([i^j for i in labels for j in Y])
Gparts=blocks([labels[i]^labels[j] for i,j in XX])
def order(parts):return [ij for block in parts for ij in cr(block,2)]
Mkeys=order(Mparts)
Gkeys=order(Gparts)
keys4=[tuple(sorted(XX[i]+XX[j])) for i,j in Gkeys]
mons=sorted(set(keys4))
assert len(mons)==213 and len(Mkeys)==372 and len(Gkeys)==465
def unpack(array,parts):
    # Each block is subjected to rational Schur complements starting with the last row.
    assert len(array)==len(order(parts))
    mat=defaultdict(int)
    for (i,j),val in zip(order(parts),array):
        mat[i,j]=mat[j,i]=val
    for block in parts:
        work={(i,j):R(mat[i,j]) for i,j in cr(block,2)}
        for k in reversed(block):
            u=work[k,k]
            assert u>0
            for i,j in cr([t for t in block if t<k],2):
                work[i,j]-=work[i,k]*work[j,k]/u
    return mat

def symmetry(k,M):
    if k>4:return
    def transform(t):
        x,y=divmod(t,6)
        if k<4: # exchange complex axes 2 and 3
            return 6*[0,2,1,3,4,5,6,8,7,9,10,11][x]+[0,2,1,3,5,4][y],(1 if x%6==5 else -1)
        flip=x in (0,1,3,5)
        return 6*[6,7,2,11,4,9,0,1,8,5,10,3][x]+[0,1,5,3,4,2][y],(-1 if flip!=(y==5) else 1)
    v=list(map(transform,range(72)))
    assert len(set(i for i,s in v))==72
    for a,(i,s) in enumerate(v):
        for b,(j,t) in enumerate(v):
            assert M.get((a,b),0)==s*t*M.get((i,j),0)

def polynomial(k,matrix,P,edges):
    # Outer products are formed in the full index (component, bracket variable).
    # Ricci is contracted with the weight only after all corrections.
    def p(pt):return [R(100+sg*x,100 if k==4 and j==2 else 100-x) for sg in (1,-1) for j,x in enumerate(pt)]
    w=p(P)
    S=defaultdict(R)
    def outer(A,B,f):
        for (a,i),u in A.items():
            for (b,j),v in B.items():
                S[a,b,i,j]+=f*u*v
    def output(i,j):return {(a,h):v for a in V for h,v in B[i,j,a].items()}
    def adj(i,j):return {(a,h):v*w[a] for a in V for h,v in B[a,i,j].items()}
    for i,j in product(V,repeat=2):
        v=output(i,j)
        outer(v,v,w[i]*w[j])
        u=adj(i,j)
        outer(u,u,-2*w[i]/w[j])
        outer(u,adj(j,i),-2)
    for a,l in product(V,T):
        S[a,a,l,l]-=w[a]*R(1 if l%6==0 else 2,625)
    for low,high in edges:
        if P not in [low,high]:continue
        L,H=p(low),p(high)
        J=[i for i in V if L[i]!=H[i]]
        K=[i for i in V if i not in J]
        u,v=L[J[0]],H[J[0]]
        assert all((L[i],H[i])==(u,v) for i in J) and u<v
        loss=((v-u)*R(2 if P==low else 3,5))**2
        for i,j in product(J,J):
            q=output(i,j)
            outer(q,q,-loss)
        for i,j in product(J,K):
            q={(a,h):L[a]*val for a in K for h,val in B[a,i,j].items()}
            q.update({(a,h):L[j]*val for a in J for h,val in B[a,j,i].items()})
            outer(q,q,-2*loss/((2*u+v)*L[j]))
    # Expand the full ordered contraction and collect sorted monomials.
    co=defaultdict(R)
    by=defaultdict(list)
    for (I,J),h in matrix.items():
        if h:by[I%6,J%6].append((I//6,J//6,h))
    for (a,b,i,j),val in S.items():
        if val:
            for r,t,c in by[a,b]:co[tuple(sorted((i,j,r,t)))]+=c*val
    assert all(not val or mon in mons for mon,val in co.items())
    return co

def checkgram(q,data):
    # Work directly in rationals. Reconstruct G / (2*d*denominator).
    idx,d,*free=data
    assert len(free)==252 and d>0 and 0<=idx<len(mons) and q[mons[idx]]
    scale=abs(q[mons[idx]])/d
    recorded={}
    array=[None]*len(Gkeys)
    it=iter(free)
    residual=q.copy()
    for pos,(i,j) in enumerate(Gkeys):
        mon=keys4[pos]
        if mon not in recorded:recorded[mon]=pos
        else:
            array[pos]=next(it)*scale
            residual[mon]-=array[pos]*(1 if i==j else 2)
    for mon,pos in recorded.items():
        i,j=Gkeys[pos]
        array[pos]=residual[mon]/(1 if i==j else 2)
    G=unpack(array,Gparts)
    actual=defaultdict(R)
    for (i,j),val in G.items():
        actual[tuple(sorted(XX[i]+XX[j]))]+=val
    assert all(actual[v]==q[v] for v in mons)
if __name__=='__main__':
    records=read('exchange.json','7a54c5bb17ebf2f7b1c68688fcfb23eb70a41b34ca3f93ccb7864c8f9735228f')+read('corners.json','7278c670b57109f84a126246552c55bdce3688d7487cbcf00dc77fe522a5b575')
    assert len(records)==10
    N=0
    for k,record in enumerate(records,1):
        m,grams=record[3:5] if k<5 else record
        M=unpack(m,Mparts)
        symmetry(k,M)
        pts,edges=regions(k)
        assert len(pts)==len(grams)
        for pt,certificate in zip(pts,grams):
            checkgram(polynomial(k,M,pt,edges),certificate)
            N+=1
        print('B'+str(k),len(pts),'PASS',flush=True)
    assert N==71
    print(N,'quartics,',N*213,'coefficient identities,',N*78+720,'positive pivots')
