"""The ten regions. Python 3.10+, standard library, exact arithmetic."""
from fractions import Fraction as F
from itertools import combinations_with_replacement as pairs, product
from functools import reduce
from operator import xor
from math import lcm
from pathlib import Path
import json

def check(ok):
    if not ok:
        raise ValueError("certificate check failed")

def blocks(tags):
    return [[i for i, v in enumerate(tags) if v == h]
            for h in sorted(set(tags))]

def positions(groups):
    return [p for group in groups for p in pairs(group, 2)]

xt = [0,3,5,0,6,0,8,11,13,8,14,8]
yt = [1,2,4,9,10,12]
mono = list(pairs(range(12), 2))
quart = [q for q in pairs(range(12), 4) if not reduce(xor, (xt[i] for i in q))]
index = {q: i for i, q in enumerate(quart)}
MB = blocks([u ^ v for u in xt for v in yt])
GB = blocks([xt[i] ^ xt[j] for i, j in mono])
MP, GP = positions(MB), positions(GB)
mi = {pair: n for n, pair in enumerate(MP)}
groups = [[] for q in quart]
for k, (i, j) in enumerate(GP):
    u = index[tuple(sorted(mono[i] + mono[j]))]
    groups[u].append((k, 1 if i == j else 2))
free = sorted(set(range(len(GP))) - {g[0][0] for g in groups})
check((len(MP), len(GP), len(quart), len(free)) == (372, 465, 213, 252))

def positive(v, partition):
    check(len(v) == len(positions(partition)) and all(type(x) is int for x in v))
    it = iter(v)
    for part in partition:
        n = len(part)
        a = [[0]*n for _ in part]
        for i, j in pairs(range(n), 2):
            a[i][j] = next(it)
        old = 1
        for k in range(n):
            d = a[k][k]
            check(d > 0)
            for i, j in pairs(range(k+1, n), 2):
                z = d*a[i][j] - a[k][i]*a[k][j]
                a[i][j], rem = divmod(z, old)
                check(rem == 0)
            old = d

def gram(q, data):
    check(all(type(v) is int for v in data))
    k, d, *w = data
    check(0 <= k < len(q) and q[k] != 0 and d > 0 and len(w) == len(free))
    a = [0]*len(GP)
    for j, v in zip(free, w):
        a[j] = 2*abs(q[k])*v
    for c, group in zip(q, groups):
        j, t = group[0]
        a[j], rem = divmod(2*d*c - sum(a[i]*b for i, b in group[1:]), t)
        check(rem == 0 and sum(a[i]*b for i, b in group) == 2*d*c)
    positive(a, GB)

def symmetry(m, g):
    if g == 1:  # interchange the last two complex coordinates
        x = [0,2,1,3,4,5,6,8,7,9,10,11]
        s = [-1,-1,-1,-1,-1,1]*2
        y, t = [0,2,1,3,5,4], [1]*6
    else:       # multiply the third complex coordinate by -i
        check(g == 2)
        x = [6,7,2,11,4,9,0,1,8,5,10,3]
        s = [-1,-1,1,-1,1,-1,1,1,1,1,1,1]
        y, t = [0,1,5,3,4,2], [1,1,1,1,1,-1]
    perm = [6*a+b for a in x for b in y]
    sign = [a*b for a in s for b in t]
    for k, (i, j) in enumerate(MP):
        h = mi[tuple(sorted((perm[i], perm[j])))]
        check(m[k] == sign[i]*sign[j]*m[h])

I = range(6)
# Linear polynomials are lists of (variable index, coefficient).
B = {w: [] for w in product(I, repeat=3)}
Z = [[[0],[1],[2]], [[1],[3,5],[4]], [[2],[4],[3,-5]]]
for j, l in product(range(3), repeat=2):
    for v in Z[(j+2) % 3][l]:
        for a, b, h in product(range(2), repeat=3):
            u, w = j+3*a, (j+1) % 3+3*b
            k, p = l+3*((a+b+h) % 2), abs(v)+6*h
            sign = (-1 if v < 0 else 1)*(-1)**((a+b+h)//2)
            B[u,w,k].append((p, sign))
            B[w,u,k].append((p, -sign))

def metric(pt, beta):
    return [F(100+e*q, 100+t*q) for e in [1,-1] for q,t in zip(pt,beta)]

def form(m, pt, beta, edges):
    p = metric(pt, beta)
    T = {ij: {} for ij in product(I, repeat=2)}
    def add(a, b, factor, left, right):
        D = T[a,b]
        for (i,s), (j,t) in product(left, right):
            key = min(i,j), max(i,j)
            D[key] = D.get(key, 0) + factor*s*t
    for a, b, i, j in product(I, repeat=4):
        add(a,b,p[i]*p[j], B[i,j,a], B[i,j,b])
        add(a,b,-2*p[a]*p[b], B[a,i,j], B[b,j,i])
        add(a,b,-2*p[a]*p[b]*p[i]/p[j], B[a,i,j], B[b,i,j])
    for a, i in product(I, range(12)):
        f = -16*p[a]*(1+(i % 6 != 0))/10000
        add(a,a,f,[(i,1)],[(i,1)])
    for lo, hi in edges:
        if pt not in (lo, hi):
            continue
        r, s = metric(lo,beta), metric(hi,beta)
        J = [i for i in I if r[i] != s[i]]
        K = [i for i in I if r[i] == s[i]]
        u, v = r[J[0]], s[J[0]]
        check(u < v and all(r[i] == u and s[i] == v for i in J))
        f = -((v-u)*(F(2,5) if pt == lo else F(3,5)))**2
        for i, j, a, b in product(J, J, I, I):
            add(a,b,f,B[i,j,a],B[i,j,b])
        for i, j in product(J, K):
            W = [[] for _ in I]
            for a in K:
                W[a] = [(k, r[a]*z) for k,z in B[a,i,j]]
            for a in J:
                W[a] = [(k, r[j]*z) for k,z in B[a,j,i]]
            for a, b in product(I, repeat=2):
                add(a,b,2*f/((2*u+v)*r[j]),W[a],W[b])
    check(all(T[a,b] == T[b,a] for a,b in T))
    q = [F(0)]*len(quart)
    for (i,j), h in zip(MP,m):
        u, a = divmod(i,6)
        v, b = divmod(j,6)
        for (c,d), val in T[a,b].items():
            k = index[tuple(sorted((u,v,c,d)))]
            q[k] += h*(1 if i == j else 2)*val
    den = lcm(*(v.denominator for v in q))
    return [v.numerator*(den//v.denominator) for v in q]

boxes = [(50,85,50,70,0,40), (50,85,50,70,40,70), (70,90,70,80,0,55),
         (55,85,35,50,0,25), (55,85,35,50,25,50), (75,85,20,35,0,35),
         (85,90,20,30,0,30), (85,95,30,45,0,45), (85,95,45,65,0,65),
         (85,97,65,74,0,74)]

def region(n, record):
    a,b,c,d,e,f = boxes[n-1]
    beta = [-1,-1,0 if n == 4 else -1]
    edges = []
    if n <= 4:
        box, bs, gens, m, grams, *extra = record
        check(all(type(i) is int for i in box+bs+gens))
        check(bs == beta and gens == ([1] if n < 4 else [2]))
        check(extra == (['B2'] if n == 2 else []))
        if n < 4:
            check(box == [e,f,a,b,c,d] and a == c and d <= b)
            pts = [(r,s,t) for r in (e,f) for s,t in [(a,a),(b,a),(b,d)]]
            if n == 2:
                pts = [(40,50,50),(70,70,70),(40,85,50),(70,85,70),
                       (40,85,70),(50,50,50),(50,85,50)]
                edges = [(pts[5],pts[1]), (pts[6],pts[3])]
        else:
            check(box == [a,b,c,d,e,f] and e == 0)
            pts = list(product([a,b],[c,d],[f]))
    else:
        m, grams = record
        check(e <= c < d == f and d <= a)
        pts = [(s,t,r) for s in (a,b) for upper in (False,True)
               for t in (c,d) for r in [t if upper else e]]
        edges = [((s,c,c),(s,d,d)) for s in (a,b)]
    positive(m, MB)
    if n <= 4:
        symmetry(m,gens[0])
    check(len(pts) == len(grams))
    for pt, data in zip(pts,grams):
        gram(form(m,pt,beta,edges),data)
    print("OK",n,"quartics",len(pts))
    return len(pts)

def read(name):
    return json.loads(Path(__file__).with_name(name).read_text(encoding='ascii'))

if __name__ == '__main__':
    a, b = read("exchange.json"), read("corners.json")
    check(len(a) == 3 and len(b) == 7)
    n = sum(region(i,r) for i,r in enumerate(a+b,1))
    check(n == 71)
    print("PASS", n, "quartics;", 8*(10+n), "blocks;", 720+78*n, "pivots")
