if not __debug__:
    raise RuntimeError("Run without -O or -OO.")
"""The four identities in the phase projection argument. Only Python's rational arithmetic."""
from fractions import Fraction as F
from math import comb

def polynomial(x, y, i, j):
    # d*n^2 times the last polynomial in the proof
    d = 1-y/4
    n = 1+3*y/4
    l = x*d
    m = x*x*d*y
    R = x*x*d*n
    z = n/2 if not i else n*(555+280*R)/1000+3*y/5   # n*w
    c = n-19*(z-n/2)/90                              # n*c(w)
    s = F(18+j,20)
    u = (110-38*l)/100
    r = (11+9*l*l)/10
    rho = r*l
    K = (221-164*l*l-64*m)/100
    D = n*(1170-65*R-(310+33*R)*l)/1000-19*(n-c)/100 # n*D
    H = n*(8+10*l*l)/5+rho*(2*l*l*n+56*z/25)          # n*H
    A = 4*r*z*K-s*u*m*n                                # n*A
    B = 2*r*s*K*l*l+(1+s)*u*m
    Y = 23*(A*A+(n*B)**2-2*A*B*c)/20+63*(n*B)**2/1000
    S = 2*d+119*y/100+rho*(2*d+187*y/100+x*x*n*n*d/10)-361*r*d/100
    return 4*K*H*(y*(2*u*D-n*u*u)-19*n*K*S/100)-19*d*Y/100

def bernstein(values):
    """Values f(j/N) to degree N Bernstein coefficients, via forward differences."""
    n = len(values)-1
    p = [F(0)]*(n+1)
    c = [F(1)]
    for j in range(n+1):
        # c encodes binom(n*X,j) in the power basis
        for k in range(j+1):
            p[k] += values[0]*c[k]
        values = [b-a for a,b in zip(values,values[1:])]
        c = [(n*a-j*b)/(j+1) for a,b in zip([F(0)]+c,c+[F(0)])]
    return [sum(p[k]*comb(i,k)/comb(n,k) for k in range(i+1)) for i in range(n+1)]

def check(i,j):
    a,b = 14,17
    table = [[polynomial(F(29*k,25*a),F(6*h,5*b),i,j) for h in range(b+1)]
             for k in range(a+1)]
    for _ in range(2):
        table = list(map(list,zip(*map(bernstein,table))))
    # Check one independent reconstruction outside the interpolation grid.
    x,y = F(5,11),F(3,7)
    def basis(n,k,t):
        return comb(n,k)*t**k*(1-t)**(n-k)
    z = sum(basis(a,k,x)*basis(b,h,y)*v for k,row in enumerate(table)
            for h,v in enumerate(row))
    assert z == polynomial(F(29,25)*x,F(6,5)*y,i,j)
    least = min(map(min,table))
    floor = least*10**7//1
    assert floor == ((647,627),(391,415))[i][j] and least > F(floor,10**7)
    print('w_index=%d s=%s: min Bernstein coefficient > %d/10^7' % (i,F(18+j,20),floor))

if __name__ == "__main__":
    for i in (0,1):
        for j in (0,1):
            check(i,j)
