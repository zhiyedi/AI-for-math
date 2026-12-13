"""No counterexample with s >= .9, .3 <= t <= .74, r >= .04, (t-r)/(1-s) >= 3.
Requires check_compact_low.py only for its Laurent polynomial and chord routines.
"""
if not __debug__:
    raise RuntimeError("Use ordinary Python without -O.")
from check_compact_low import Poly, R, a, b, k as c, lower
from collections import defaultdict
from functools import cache
from math import comb

I = range(3)
T = a,b,c
cyc = [(i,(i+1)%3,(i+2)%3) for i in I]

def source(f,g,h,n):
    # In order: p_i, q_i, A_i and q_j+q_l-4V_i+B_i.
    G,N = (f,g,h),(0,0,n)
    def blocks(real):
        K = []
        for i,j,l in cyc:
            t,x,y = T[i],T[j],T[l]
            X,Y = G[j]/y+G[l]/x,N[j]/y+N[l]/x
            S,W = G[j]+G[l],N[j]+N[l]
            if real: K.append((G[i]-S-Y,G[i]/(a*b*c)-X-W,N[i]*t*t))
            else: K.append((-X+N[i]*t*t-W,N[i]*t*t/(a*b*c)-S-Y,G[i]))
        def L(i,j): return K[i][0]+K[i][1]*T[j]+K[i][2]*(1/a+1/b+1/c-1/T[j])
        return ([L(i,i) for i in I],
                [L(j,l)+L(l,j)+(4 if real else -4)*(N[i]-G[i]) for i,j,l in cyc])
    P,A = blocks(True)
    Q,B = blocks(False)
    return P+Q+A+B

b0,x = a,b
z = (R(12,13)-b0)*x
c0 = b0+z
T0 = 3+4*b0+2*c0+3*b0*c0
h = R('.68')-b0/4+R('.28')*x
D0 = R('.65')+R('.15')*x
g = h+b0+D0*z
f = g+R('.47')*b0+R('.40')*x
n = Poly(1)
L,M,C = 2*f,2*g,2*(1-h)

@cache
def lift(e,limits):
    value = Poly(1)
    for i,(lo,hi),num,den in zip(e,limits,(z,b0,c0),(T0,1,1)):
        value *= num**(i-lo)*den**(hi-i)
    return value

def divide_z(p):
    # Divide by x and then by 12/13-b. Keep the equality as a separate test.
    q = p/x
    assert min(e[1] for e in q)>=0
    out = Poly(0)
    while q:
        m = max(e[0] for e in q)
        assert m>0
        t = Poly({(i-1,j,l):-s for (i,j,l),s in q.items() if i==m})
        q -= t*(R(12,13)-b0)
        out += t
    assert out*z==p
    return out

def convert(parts):
    limits = tuple((min(0,*col),max(0,*col)) for col in zip(*(e for p in parts for e in p)))
    numerator = sum(k*sum(value*lift(e,limits) for e,value in p.items())
                    for k,p in zip((f,g,h,n),parts))
    return numerator,lift((0,0,0),limits)

def targets():
    raw = [source(*(int(i==j) for i in range(4))) for j in range(4)]
    rows = [convert(parts) for parts in zip(*raw)]
    # Cancel the removable factors from q2, q3 before taking products.
    for i in (4,5):
        rows[i] = tuple(divide_z(p) for p in rows[i])
    (p1,t1),(p2,t2),(p3,t3),(q1,t4),(q2,t5),(q3,t6) = rows[:6]
    yield 'P', [e[0] for e in rows[6:9]]+[p3,(p1-C*t1)*p3-M*(L+M)*t1*t3,
                                           (p2-C*t2)*p3-L*(L+M)*t2*t3]
    Q = [e[0] for e in rows[9:12]]+[q3]
    for j in [-1,1]:
        Q += [(q1+j*C*t4)*q3-M*(M+j*L)*t4*t6,
              (q2+j*C*t5)*q3-L*(L+j*M)*t5*t6]
    yield 'Q',Q

@cache
def basis(i,n,left,right):
    rho = R(1,20)
    m,r = (right+left)/2,(right-left)/2
    p,q = m-r*rho,r-m*rho
    out = [R(0)]*(n+1)
    for j in range(i+1):
        for k in range(n-i+1):
            out[j+k] += comb(i,j)*p**(i-j)*q**j*comb(n-i,k)*(-rho)**k
    return out

def prove(p,B,X):
    for d,(left,right) in enumerate([B,X]):
        deg = max(e[d] for e in p)
        vals = defaultdict(R)
        for e,k in p.items():
            for j,v in enumerate(basis(e[d],deg,left,right)):
                vals[e[:d]+(j,)+e[d+1:]] += v*k
        p = vals
    assert all(l==0 for i,j,l in p)
    center = p[0,0,0]
    lo = lower({(j,i):s for (i,j,l),s in p.items()})
    assert lo>center/100>0
    return (1000*lo)//center

def verify():
    Bs = [(R(13,87),R(1,3)),(R(1,3),R(7,13))]
    Xs = [(R(0),R(1,3)),(R(1,3),R(1))]
    for phase,polys in targets():
        values = [min(prove(p,B,X) for B in Bs for X in Xs) for p in polys]
        table = {'P':[649,373,570,525,17,88], 'Q':[53,172,323,510,53,52,52,22]}
        assert values == table[phase]
        print(phase,'lower bound / central value, per mille rounded down:',values)

if __name__=='__main__':
    verify()
