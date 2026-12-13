"""Verify the fixed-axis Ricci estimates. Uses only Python's standard library."""
from fractions import Fraction as R
from math import comb
from collections import defaultdict
from pathlib import Path
import json


class Form(dict):
    """Sparse real quadratic form, with the full coefficient of each monomial."""
    def __add__(self, other):
        result = Form(self)
        if other == 0:
            return result
        for ij, v in other.items():
            result[ij] = result.get(ij, 0) + v
        return result

    __radd__ = __add__

    def __mul__(self, scalar):
        return Form((ij, k*scalar) for ij, k in self.items() if k and scalar)

    __rmul__ = __mul__

    def __neg__(self):
        return self*(-1)

    def __sub__(self, other):
        return self+(-other)


class Linear:
    """Complex linear form in 46 real indeterminates."""
    def __init__(self, r=None, i=None):
        self.r = r or {}
        self.i = i or {}

    def __mul__(self, c):
        return Linear({j: c*a for j, a in self.r.items()}, {j: c*a for j, a in self.i.items()})

    __rmul__ = __mul__

    def bar(self):
        return Linear(self.r, {j: -a for j, a in self.i.items()})

    def __add__(self, other):
        def pair(a, b):
            return {i: a.get(i, 0)+b.get(i, 0) for i in a.keys() | b.keys()}
        return Linear(pair(self.r, other.r), pair(self.i, other.i))

    def __sub__(self, other):
        return self+(-1)*other


def dot(x, y):
    # Re(conj(x)*y)
    out = defaultdict(int)
    for a, b in [(x.r, y.r), (x.i, y.i)]:
        for i, u in a.items():
            for j, v in b.items():
                out[min(i, j), max(i, j)] += u*v
    return Form(out)


def inner(x, y):
    return sum(dot(a, b) for a, b in zip(x, y))


def norm(x):
    return inner(x, x)


def col(A, i):
    return [row[i] for row in A]


def mat(base, herm=False):
    a = [[None]*3 for _ in range(3)]
    for i in range(3):
        a[i][i] = Linear({base+i: 1}, {} if herm else {base+i+3: 1})
        j, k = (i+1) % 3, (i+2) % 3
        u = base+(3 if herm else 6)+i
        a[j][k] = Linear({u: 1}, {u+3: 1})
        a[k][j] = a[j][k].bar() if herm else a[j][k]
    return a


x = Linear({0: 1})
x2 = dot(x, x)
W, Y, N, P = mat(1), mat(13), mat(25), mat(37, True)
trP = P[0][0]+P[1][1]+P[2][2]
V = [[(trP if i == j else Linear())-P[i][j].bar() for j in range(3)] for i in range(3)]
m = [norm(col(W, i)) for i in range(3)]
p = [inner(col(W, i), col(Y, i)) for i in range(3)]
r = [norm(col(N, i)) for i in range(3)]
# Indices of 1, W33, Y33, P33, including both parts when complex.
scaled = {0, 3, 6, 15, 18, 39}


def scale(f, t, shift=0):
    return Form(((i, j), a * t**(shift-int(i in scaled)-int(j in scaled)))
                for (i, j), a in f.items() if a)


def principal(v, t, pa):
    """Cleared quadratic lower bound after scaling."""

    delta, k1, k2, nu, g, low_s, clear = pa
    a = [1+v*t, R(1), t]
    weights = [1+delta*t, R(1), nu]
    angles = [k1*t, k2*t, nu]
    q = Form()
    for i in range(3):
        j, k = (i+1)%3, (i+2)%3
        u = [a[l]*W[l][i]+a[i]*N[l][i] for l in range(3)]
        H = (a[i]**2-a[j]**2-a[k]**2)*x2
        H += (a[i]**2-a[k]**2)*p[j]+(a[i]**2-a[j]**2)*p[k]+norm(u)

        z = g*t if i < 2 or not low_s else R(0)
        shift = R(0) if low_s else z
        alpha = 1-angles[i]/(2*weights[i])
        for l in (j,k):
            y = [z*P[a0][l]+shift*(Y[a0][l]-W[a0][l]) for a0 in range(3)]
            correction = 2*(dot(y[l],u[i])-dot(y[i],u[l]))
            correction -= z*z*p[l]+2*z*shift*dot(x,Y[l][l]-W[l][l])
            correction -= shift*shift*(p[l]-m[l])
            H += alpha*correction
        J = (a[k]**2*dot(W[k][k], Y[j][j])+a[j]**2*dot(W[j][j], Y[k][k])
             -2*a[j]*a[k]*dot(W[j][k], Y[j][k]))
        B = [u[l]+a[l]*W[l][i] for l in range(3)]
        D = 2*a[j]*a[k]*x2+J+a[i]*(dot(x, B[i])+inner(col(V, i), B))
        q += weights[i]*H+angles[i]*D
    if low_s:
        q -= t*t*R(1,32)*x2
    else:
        q -= t*t*R(1,25)*x2
    return scale(q,t) if clear else q


def constraints(s,t):
    """Equality and nonnegative forms. s denotes the upper bound."""
    eq, pos = {}, {}
    ds,dt = 1/(1-s*s),1/(1-t*t)
    det = [inner([u.bar() for u in col(W,i)],col(N,i)) for i in range(3)]
    for i in range(3):
        j, k = (i+1)%3, (i+2)%3
        y, v = col(Y, i), col(P, i)
        eq['N%d'%i] = dot(W[j][j].bar(), W[k][k])-dot(W[j][k].bar(), W[j][k])-dot(x,N[i][i])
        eq['G%d'%i] = norm(v)+p[i]-norm(y)
        eq['T%d'%i] = (sum(dot(V[i][l], W[i][l]) for l in range(3))
                       -dot(Y[j][j], N[k][k])-dot(Y[k][k], N[j][j])
                       +2*dot(Y[j][k], N[j][k]))
        pos['sector%d'%i] = (ds+1)*p[i]-ds*m[i]-norm(y)
        for l in (j, k):
            pos['N%d%d'%(i,l)] = s*s*m[l]-r[i]

        eq['EP%d'%i] = p[i]-dot(x,P[i][i])
        eq['Y%d'%i] = inner(v,col(W,i))-dot(x,Y[i][i]-W[i][i])
        if i:
            eq['D%d'%i] = det[i]-det[0]
        pos['row%d'%i] = s*s*x2-m[i]
        pos['C%d'%i] = (ds+dt-2)*(p[j]+p[k])-norm(col(V,i))
        pos['N3%d'%i] = s*s*t*t*x2-r[i]
        pos['r%d'%i] = t*t*(s*s+t*t)*x2-t*t*m[i]-r[i]
    pos['mass'] = (s*s+2*t*t)*x2-sum(m)
    pos['massP'] = (ds+2*dt-3)*x2-sum(p)
    pos['massN'] = ((2*s*s*t*t+t**4)/(s*s+2*t*t))*sum(m)-sum(r)
    tw,tn = [B[0][0]+B[1][1]+B[2][2] for B in [W,N]]
    pos['L0'] = s*s*(dot(tw,tw)+sum(m))-dot(tn,tn)-sum(r)
    return eq,pos


def order(f):
    return max(int(i in scaled)+int(j in scaled) for (i,j), a in f.items() if a)


def bern(n, z):
    return [comb(n,i)*z**i*(1-z)**(n-i) for i in range(n+1)]


def interpolate(vals, nodes):
    """Bernstein interpolation by exact elimination."""
    n = len(nodes)
    A = [bern(n-1, z) for z in nodes]
    v = list(vals)
    for i in range(n):
        z = 1/A[i][i]
        A[i] = [x*z for x in A[i]]
        v[i] = v[i]*z
        for j in range(n):
            if j == i:
                continue
            z = A[j][i]
            A[j] = [x-z*y for x,y in zip(A[j], A[i])]
            v[j] -= z*v[i]
    return v


def groups():
    for par in [0, 1]:
        g = [] if par else [0]
        for b in [1, 13, 25, 37]:
            if b == 37 and par:
                continue
            g.extend([b+3*par+i for i in range(3)])
        yield g
        for i in range(3):
            yield [b+6+3*par+i for b in [1,13,25]]+[40+3*par+i]


def check_form(f):
    """Return the least LDL pivot of twice the matrix."""
    M = [[R(0)]*46 for _ in range(46)]
    where = {i:k for k,g in enumerate(groups()) for i in g}
    for (i,j), a in f.items():
        if a and where[i] != where[j]:
            raise ValueError(('cross-block entry', i,j,a))
        M[i][j] += a
        M[j][i] += a
    pivots = []
    for g in groups():
        for k,i in enumerate(g):
            p0 = M[i][i]
            if p0 <= 0:
                raise ValueError(('nonpositive pivot', i, p0))
            pivots.append(p0)
            for j in g[k+1:]:
                for l in g[k+1:]:
                    M[j][l] -= M[j][i]*M[i][l]/p0
    return min(pivots)



def nodes(n):
    return [R(j+1,n+1) for j in range(n+1)]


def weights(data,den):
    if len(data) not in [4,5] or any(type(a) is not int for a in data):
        raise ValueError('weight format')
    out = [R(a,den) for a in data]
    if min(out) < 0 or max(out)>1:
        raise ValueError('weight bounds')
    if len(out)==5 and out[3]+out[4]/2>1:
        raise ValueError('weight bounds')
    return out


def correction(eq,pos,key,num):
    if key in eq:
        return num*eq[key]
    if num < 0:
        raise ValueError(('negative multiplier',key))
    return -num*pos[key]


def report(tag,pivots):
    p0 = min(pivots)
    if not isinstance(p0,R) or p0 <= R(1,10000):
        raise ValueError(('pivot bound',tag,p0))
    print(tag,'OK controls',len(pivots),'2M min pivot x10^6 floor',p0*10**6//1)


def check_low(eq,pos,rows,g,den,small,wt=None):
    nv, nt = 2, 3
    right = R(21,50) if small else R(1,4)
    top = R(1) if small else R(1,2)
    if len(rows) != nv+1:
        raise ValueError('number of rows')
    def pa(v,t):
        if small:
            return R(3,8),R(1),R(1),R('.45')+R('.3')*t,g,True,True
        d,k1,k2,nu0,nu1 = wt
        return d,k1,k2,nu0+nu1*t,g,False,True
    grid = []
    for z in nodes(nt):
        t = top*z
        colvals = [principal(v,t,pa(v,t)) for v in [right*u for u in nodes(nv)]]
        grid.append(interpolate(colvals,nodes(nv)))
    pivots = []
    for i,row in enumerate(rows):
        vals = []
        for j,z in enumerate(nodes(nt)):
            F = grid[j][i]
            for key,nums in row.items():
                if not all(type(x) is int for x in nums):
                    raise TypeError(key)
                f = eq[key] if key in eq else pos[key]
                k = order(f)
                if len(nums) != 1+nt-k:
                    raise ValueError(('degree',key,k,len(nums)))
                if key in pos and min(nums)<0:
                    raise ValueError(('sign',key))
                num = sum(a*b for a,b in zip(nums,bern(nt-k,z)))/den
                F += scale(correction(eq,pos,key,num),z*top,k)
            vals.append(F)
        pivots.extend(check_form(f) for f in interpolate(vals,nodes(nt)))
    report('s <= .55' if small else 'tau <= .5',pivots)


def check_high(eq,pos,rec,g,den):
    raw = rec['weights']
    if len(raw) != 2 or any(len(a)!=4 for a in raw):
        raise ValueError('weight degree')
    w = [weights(a,den) for a in raw]
    def pa(z):
        return [(1-z)*a+z*b for a,b in zip(w[0],w[-1])]+[g,False,False]
    grid = []
    nv,nt = 2,2+len(raw)
    for z in nodes(nt):
        t = (1+z)/2
        colvals = [principal(R(21,50)*u,t,pa(z)) for u in nodes(nv)]
        grid.append(interpolate(colvals,nodes(nv)))
    keys,data = rec['keys'],rec['high']
    if len(data)!=(nv+1)*(nt+1) or len(set(keys)) != len(keys):
        raise ValueError('table dimensions')
    pivots = []
    for i in range(nv+1):
        control = interpolate([row[i] for row in grid],nodes(nt))
        for j,F in enumerate(control):
            vals = data[(nt+1)*i+j]
            if len(vals)!=len(keys) or any(type(a) is not int for a in vals):
                raise ValueError('non-integral or missing multiplier')
            for key,num in zip(keys,vals):
                F += correction(eq,pos,key,R(num,den))
            pivots.append(check_form(F))
    report('tau >= .5',pivots)


def verify():
    def data(name):
        return json.loads(Path(__file__).with_name(name).read_text(encoding='utf8'))
    eq,pos=constraints(R('.55'),R('.55'))
    check_low(eq,pos,data('quant55.json'),R('-.45'),10000,True)
    rows = data('sharp8.json')
    if len(rows) != 1:
        raise ValueError('number of regions')
    for rec,st in zip(rows,[('0.75','0.35')]):
        if (rec['s'],rec['t']) != st or rec['g']!='-0.35' or rec['den']!=10**6:
            raise ValueError('unexpected settings')
        print('spectral bounds',st)
        eq,pos=constraints(R(rec['s']),R(rec['t']))
        g,den=R(rec['g']),rec['den']
        check_low(eq,pos,rec['low'],g,den,False,weights(rec['low_w'],den))
        check_high(eq,pos,rec,g,den)


if __name__=='__main__':
    verify()
