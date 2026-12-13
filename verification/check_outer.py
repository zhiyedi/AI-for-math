if not __debug__:
    raise RuntimeError("Run without -O or -OO.")
"""Exact polynomial checks for the outer layer. Uses only the Python standard library."""
from fractions import Fraction as F
from math import isqrt, comb, gcd

class P:
    """Sparse polynomials in two variables, with one common denominator."""
    def __init__(self,a,d=1):
        if type(a)==dict:
            self.a={k:v for k,v in a.items() if v}
            h=gcd(d,*self.a.values())
            self.d=d//h
            if h>1:self.a={k:v//h for k,v in self.a.items()}
        else:
            x=F(a,d)
            self.d=x.denominator
            self.a={(0,0):x.numerator} if x else {}
    def __neg__(self):
        return P({k:-v for k,v in self.a.items()},self.d)
    def __add__(self,b):
        if not isinstance(b,P):b=P(b)
        c={k:v*b.d for k,v in self.a.items()}
        for k,v in b.a.items():c[k]=c.get(k,0)+v*self.d
        return P(c,self.d*b.d)
    __radd__=__add__
    def __sub__(self,b):return self+(-b)
    def __rsub__(self,b):return -self+b
    def __mul__(self,b):
        if not isinstance(b,P):b=P(b)
        c={}
        for (i,j),v in self.a.items():
            for (r,s),w in b.a.items():
                k=i+r,j+s
                c[k]=c.get(k,0)+v*w
        return P(c,self.d*b.d)
    __rmul__=__mul__
    def __truediv__(self,b):return self*F(1,b)
    def __pow__(self,n):
        assert type(n)==int and n>=0
        q=P(1)
        for _ in range(n):q=q*self
        return q

def transform(A,L,R,n):
    """Power coefficients along the rows -> degree n Bernstein coefficients on [L,R]."""
    # (1+t)^n f((L+Rt)/(1+t)); divide the i-th coefficient by binom(n,i).
    rows=[]
    for row in A:
        z=[F(0)]*(n+1)
        for j,a in enumerate(row):
            if not a:continue
            for k in range(j+1):
                c=a*comb(j,k)*L**(j-k)*R**k
                for h in range(n-j+1):
                    z[h+k]+=c*comb(n-j,h)
        rows.append([v/comb(n,i) for i,v in enumerate(z)])
    return list(map(list,zip(*rows)))

def check(p,l,r,b,t,n=None,m=None):
    i=max(x for x,y in p.a)
    j=max(y for x,y in p.a)
    if n is None:n=i
    if m is None:m=j
    assert i<=n and j<=m
    A=[[F(p.a.get((i,j),0),p.d) for i in range(n+1)] for j in range(m+1)]
    A=transform(transform(A,l,r,n),b,t,m)
    return min(map(min,A))

X,Y=P({(1,0):1}),P({(0,1):1})
E=F(39,400)
def lower(x):
    return F(isqrt((x.numerator*10**10)//x.denominator),10**5)
def upper(x):
    return lower(x)+F(1,10**5)
def constants(b,c):
    a=max(F(3,10),b)
    T=min(F(1,2),c+F(3,20))
    phi=a*b
    psi=T*c
    B=(a*a+b*b)/2
    h=(T+c)/2
    t0=T-F(3,20)
    d=lambda x: 1/(1-x*x)
    dT,db,dc,d0=map(d,(T,b,c,t0))
    g=upper(dT)
    gb=lower(db)
    k=lower(1/dT)
    kb=upper(1/db)
    g0=(g+gb)/2
    k0=(k+kb)/2
    chi=F('.76')*(1-b*b)
    U=dT+dc+F('.11')*(dT-dc)
    A=F('1.9025')-F('1.9')*psi
    xmax=upper(U/A)
    K0=2*(1-F('.11')*min(F('.60'),(T*T-b*b)/(T*T+b*b)))/(1-B)
    lam=F('3.99')/upper(dT*dc)
    Wm=(1+E)*(1-b*b)
    Vm=2*(1-b*b)+E*max(0,-2*(1-b*b)+dT*(2*T*T+2*T+psi*(1+T*T)))
    q0=(max(2*(1-B),Vm)+chi*(F('2.54')*h+F('1.02')*E*xmax))/(F('2.828')*F('1.76')-F('.74')*F('.15')**2-F('1.415')*(1+psi)*E*xmax**2)
    ga=F('3.56')*db*(1-T)
    Qa=E*(F('2.54')*chi)**2/(4*ga*F('1.76'))
    E0=(dT-d0)*chi*F('.708')
    E1=E*(F('.51')*chi*chi+4*(1+psi)*dT*dc*q0*q0)
    mu=F('.975')*T*T*lower(dT)*F('.943')+(gb*F('.943')-(g-gb)*F('.056')-F('1.056')*dT*g*(T*T-t0*t0))/2-(kb-k)*F('.056')-F('.528')*dT*dT*T*T
    kap=(F('.975')*k*F('.365')+(kb-k)*F('.36'))*chi
    am=g+upper(1/dT)/2+psi*g+((1+psi)*(g-gb)+(kb-k)/2)*T/2
    aq=g0*(1+psi)+k0/2
    assert F('.48')+F('.24')**2*F('1.20')<=2*F('.95')**2*(1-T)/A
    assert xmax<=F('1.37')
    return locals()

def positive(row,i,j,h):
    z=row
    d=1-F('.24')*Y
    n=1+F('.76')*Y
    l=X*d
    m=X**2*d*Y
    R=X**2*d*n
    P1=(1-z['psi'])*n+(z['T']+z['psi'])*Y
    P2=(1-z['psi'])*n-(z['T']-z['psi'])*Y
    J=P1*P2
    W=J/2 if i==0 else (J+(1+z['T'])*Y*P2+n*(z['E0']+z['E1']*R)*P1)/2
    co=J-E*(W-J/2)/F('.95')
    K=z['U']+F('.01')-z['A']*l*l-F('.638')*m
    D=F('.975')*z['k']*J+E*(z['mu']*J+z['k']*co-z['kap']*R*J-l*J*(z['am']+z['aq']*z['q0']*E*R))
    s=F(19+j,20)
    psi=z['phi'] if h==0 else z['psi']
    u=F('.99')-F('.26')*l
    r=F('.70')+2*l*l
    rho=r*l
    theta=F('.35')
    H0=z['K0']+2*(1+rho)*l*l
    H=theta*H0*J+rho*z['ga']*W
    S=2*l*l+z['Wm']*m+rho*(2*l*l+z['Vm']*m-z['lam']*l+z['Qa']*R**2)-(1-theta)*H0*z['B']
    B1=2*r*s*K*l*l
    B2=(1+s)*z['g0']*u*m
    A=4*r*K*W+J*(psi*B2-s*z['k0']*u*m)
    B=(1-psi)*B1+B2
    V=A*A+(B*J)**2-2*A*B*co
    U=F('.086')*l*(B1+B2)*z['q0']*E*R
    return 4*K*H*(m*(2*u*D-u*u*J)-E*J*(K*S+U))-E*l*l*V

def negative(i):
    t,r = X,X*Y
    h,b = (t+r)/2,(t-r)/2
    B = (t*t+r*r)/2
    a = F('3.66')*(1-t*r)-F('.022')
    d = (1-B)*(F('.62')*a+F('3.52')*(1-B))
    M = i*(11*(1-B)**2-F('1.90')*a)
    L = F('5.50')*d-F('1.76')*M
    e = F('.80')*(F('2.83')*b+F('.106'))
    c1 = 2*(1-B)+2*h*(1-t*r)+e
    c2 = F('2.10')-2*r*r+e
    return ((2*h*h*a*d-B*h*(c1*L+c2*M*a)-F('.055')*B*L)*(1-r*r)
            +F('.95')*B*h*a*d)

if __name__=='__main__':
    for i in (0,1):
        N=negative(i)
        v=check(N,F('.30'),F('.50'),F('.5'),F(1),13,12)
        assert v>F((272,245)[i],1000)
        print('negative',i,'minimum coefficient >',(272,245)[i],'/ 1000')
    for b,c,expected in [(15,30,(527,631)),(30,40,(190,243)),
                         (40,45,(293,356)),(45,50,(244,282))]:
        z=constants(F(b,100),F(c,100))
        for i in (0,1):
            vals=[check(positive(z,i,j,h),F(0),z['xmax'],F(0),F(150,161),18,20)
                  for j in (0,1) for h in (0,1)]
            assert min(vals)>F(expected[i],10**6)
            print('positive',b,c,i,'minimum coefficient >',expected[i],'/ 10^6',flush=True)
