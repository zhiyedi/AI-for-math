"""Seven complex simple algebras. Python 3.9+, standard library."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations, product

def check(ok):
    if not ok:
        raise ArithmeticError("verification failed")

def diag(v):
    return {(i,i): a for i,a in enumerate(v) if a}

def edge(i,j,s):
    return {(i,j): 1, (j,i): s}

def pairs(n):
    return list(combinations(range(n),2))

def tensor(X,Y):
    return {(2*i+k,2*j+l): a*b for (i,j),a in X.items()
            for (k,l),b in Y.items()}

def comm(X,Y):
    Z = defaultdict(int)
    for (i,j),a in X.items():
        for (k,l),b in Y.items():
            if j == k: Z[i,l] += a*b
            if l == i: Z[k,j] -= a*b
    return {p:t for p,t in Z.items() if t}

def b(X,Y):
    return -sum(a*Y.get((j,i),0) for (i,j),a in X.items())

def verify(name,base,plus,minus,div=1,scale=()):
    n = len(base)
    X,s,w = zip(*base)           # matrix, theta sign, weight class
    B = [b(A,A) for A in X]
    q = [F(s[i]*B[i],div) for i in range(n)]
    check(min(q)>0 and all(b(X[i],X[j])==0 for i,j in pairs(n)))
    # Real basis X_0,...,X_(n-1), i X_0,...,i X_(n-1).
    signs = list(s)+[-t for t in s]
    d = [q[i%n]*(plus if t>0 else minus)[w[i%n]]
         for i,t in enumerate(signs)]
    check(min(d)>0)
    C = {}
    for i,j in pairs(n):
        Z = comm(X[i],X[j])
        rem = defaultdict(int,Z)
        for k,A in enumerate(X):
            c = F(b(Z,A),B[k])
            if not c: continue
            check(s[i]*s[j]==s[k])
            for p,t in A.items(): rem[p] -= c*t
            for u,v in product(range(2),repeat=2):
                a,bb,l = i+n*u, j+n*v, k+n*(u^v)
                C[a,bb,l] = c*(-1)**(u*v)
                C[bb,a,l] = -C[a,bb,l]
        check(not any(rem.values()))
    # Koszul coefficients G[i,j,k] of nabla_i e_j along e_k.
    G = defaultdict(int)
    for (i,j,k),v in C.items():
        G[i,j,k] += v/2
        G[k,i,j] -= v*d[k]/(2*d[j])
        G[j,k,i] += v*d[k]/(2*d[i])
    I = range(2*n)
    check(all(sum(G.get((i,k,i),0) for i in I)==0 for k in I))
    M = G.copy()
    for (k,j,i),v in C.items(): M[j,k,i] += v
    rows = defaultdict(list)
    for (j,k,i),v in M.items():
        if v: rows[i,k].append((j,v))
    R = [[F(0) for l in I] for j in I]
    for (i,l,k),v in G.items():
        for j,t in rows[i,k]: R[j][l] -= v*t
    check(all(R[i][j]==R[j][i] for i,j in pairs(2*n)))
    h = [dict(scale).get(i%n,1) if signs[i]<0 else 1 for i in I]
    for sign in (1,-1):
        table = defaultdict(set)
        for i,t in enumerate(signs):
            if t!=sign: continue
            L = -h[i]*R[i][i]-sum(h[j]*abs(R[i][j]) for j in I if j!=i)
            check(100000*L > h[i]*d[i])
            a = i%n
            if name[0]=="C":
                check(L == -R[i][i])
                L /= q[a]
            key = w[a] if name[0]=="C" else a
            if name=="G2" and a>=2: key = w[a]+1
            table[key].add(L)
        check(all(len(v)==1 for v in table.values()))
        vals = [next(iter(table[k])) for k in sorted(table)]
        if name[0]=="B":
            i = vals.index(min(vals))
            print(name,sign, int(1000*vals[i]), edges[i])
        else:
            print(name,sign, [int(1000*v) for v in vals])

for n,P,N in [
 (5,[20,77,76,160,76,53,156,20,114,117],
    [3,91,57,173,93,91,177,26,207,203]),
 (7,[3,10,18,20,13,9,14,20,21,8,14,7,14,20,7,5,21,16,21,20,21],
    [20,33,27,25,6,36,28,26,25,1,29,21,8,22,36,1,25,28,25,24,22])]:
    edges = [(i+1,j+1) for i,j in pairs(n)]
    A = [(edge(i,j,-1),1,k) for k,(i,j) in enumerate(pairs(n))]
    verify("B"+str(n//2),A,P,N)

A = [(diag([1,-1,0]),-1,0),(diag([1,1,-2]),-1,1)]
for i,j in pairs(3):
    for s in (-1,1): A.append((edge(i,j,s),-s,len(A)))
verify("A2",A,[60,6,60,5,34,41,47,46],[63,81,63,1,57,58,51,40],
       scale={0:3})

T = []
for X,s,k in A:
    Y = {(i+1,j+1):a for (i,j),a in X.items()}
    Y.update({(j+4,i+4):-a for (i,j),a in X.items()})
    T.append((Y,s,0 if k<2 else 1+k%2))
for s in (1,-1):
    for i in range(3):
        j,k = (i+1)%3,(i+2)%3
        X = {(0,i+1):-2*s,(0,i+4):-2,(i+1,0):1,(i+4,0):s,
             (j+1,k+4):-s,(k+1,j+4):s,(j+4,k+1):-1,(k+4,j+1):1}
        T.append((X,s,3 if s==1 else 4))
verify("G2",T,[3,25,25,18,14],[1,29,29,20,27],div=2,
       scale={2:2,4:2,6:2})

for n in (3,4,5):
    E = diag([1]*n)
    T = [(tensor(edge(i,j,-1),diag([1,1])),1,0) for i,j in pairs(n)]
    for a,L in enumerate([edge(0,1,-1),diag([1,-1]),edge(0,1,1)]):
        s,k = (1 if a==0 else -1),3*a+1
        T.append((tensor(E,L),s,k))
        for t in range(1,n):
            T.append((tensor(diag([1]*t+[-t]),L),s,k+1))
        for i,j in pairs(n):
            T.append((tensor(edge(i,j,1),L),s,k+2))
    verify("C"+str(n),T,[29,17,17,27,5,6,30,17,10,28],
                         [38,8,20,43,40,1,37,22,22,42])
