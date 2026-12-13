"""Exact certificate for the weighted real-column bound on .85 <= s <= .90."""
from fractions import Fraction as Q
from math import comb, isqrt, lcm
from collections import defaultdict

class Poly(dict):
    """Powers (i,j) denote u^i x^j on input, y^i x^j after substitution."""
    def __init__(self,t):
        super().__init__(t if isinstance(t,dict) else {(0,0):Q(t)})
    def __add__(self,b):
        c=self.copy()
        for k,v in Poly(b).items():
            c[k]=c.get(k,0)+v
        return Poly(c)
    __radd__=__add__
    def __neg__(self):return self*(-1)
    def __sub__(self,b):return self+(-b)
    def __rsub__(self,b):return -self+b
    def __mul__(self,b):
        c=defaultdict(int)
        b=Poly(b)
        for (i,j),v in self.items():
            for (k,h),w in b.items():
                c[i+k,j+h]+=v*w
        return Poly(c)
    __rmul__=__mul__
    def __pow__(self,n):
        p=Poly(1)
        for _ in range(n):p=p*self
        return p

u=Poly({(1,0):Q(1)})
x=Poly({(0,1):Q(1)})
def floorroot(f):
    return Q(isqrt(int(f*10**8)),10**4)

def forms(lo,hi,mu=14,coef=('.15','1.1'),rad='.85',gm='.13'):
    lo,hi=Q(lo),Q(hi)
    A,a=1-lo**2,1-hi**2
    d0=floorroot(Q('1.6')*lo**2/Q('2.084'))
    d1=floorroot((1+lo**2-Q('.08')*lo)/Q('2.084'))
    U=d0+(d1-d0)*x**2
    B=Q('2.089')-Q('2.084')*u**2*U**2
    l=u*x
    m=u**2*(1-x**2)
    c1=Q('.708')*l**2+Q('.933')*m
    C=A*c1
    Z=Q('1.018')+(Q('.316')-Q('.052')*x**2)*u**2-Q('.40')*x**2
    P=(2+a-a*Z)*(1-Q('.39')*C)+2*a*(1+Q('.328')*C)
    tau2=A*(2*Z-1-A*Z**2)
    j=Q(coef[0])+Q(coef[1])*x**2
    c=1+j*l
    k=j*l*(1+Q('.5')*j*l)
    theta=1+Q('.80')*k
    gamma=1-Q(gm)*u**2
    delta=Q('.033')*(1+Q('.354')*C)+Q('.098')*l
    loss=delta+Q('.1021')*(1+hi)**2*(1+Q('.2')*hi)*(1+Q('.354')*C)*(1-gamma)
    N2=(4*Z-Q('.82')*l**2)**2+(Q('3.37')*c1)**2
    K=theta*(2-Q('1.415')*C)+2*(1+k)*l**2
    T=1+l**2
    V=K*T+mu*l**2
    E=2*x**2+(1+A)*(1-x**2)
    J=u*(2*x**2+Q('1.724')*(1-x**2))-(Q('3.84')-Q('.27')*C**2)*x
    h=x*j*(1+Q('.5')*j*l)
    G=4*T*V*(E+h*J)+T**2*h**2*N2+4*V*Q('.04')*mu*x**2
    p=((1+hi)/2)**2
    W=B*theta+gamma**2*m*(-Q('.4')*lo**2*theta+
      p*c**2*(1+Q('.04')*hi**2)+Q('.4')*hi*(p*(c**2-theta)+Q('.17')*theta))
    for y in (a,A):
        f=(3-y*Z)*y
        m2=(j*P-(1+c)*f)**2+tau2*(j+(1+c)*A)**2
        D=((1+c)*P-j*l**2*f-l*(m2+Q(rad)**2)*(Q(1,2)/Q(rad)))*Q(1,4)-c*loss
        F=(1-x**2)*D**2*4*T*V*theta-A*W*G
        yield D,F,U

def scale(p,U):
    n=max(i for i,j in p)
    z=Poly(0)
    for i in range(n+1):
        z=z*U+Poly({(k,j):v for (k,j),v in p.items() if k==i})
    return z

def bern(p,di=0,dj=0):
    n=max(i for i,j in p)+di
    m=max(j for i,j in p)+dj
    data={(i,j):v/(comb(n,i)*comb(m,j)) for (i,j),v in p.items()}
    fac=lcm(*(v.denominator for v in data.values()))
    a=[[int(data.get((i,j),0)*fac) for j in range(m+1)] for i in range(n+1)]
    def transform(a):
        return [[sum(comb(h,k)*r[k] for k in range(h+1)) for h in range(len(r))] for r in zip(*a)]
    return transform(transform(a)),fac


def verify(low,high,dlimit,flimit):
    for D,F,U in forms(low,high):
        for label,p,degree,limit in [('D',D,(9,25),dlimit),('Phi',F,(28,76),flimit)]:
            data,factor=bern(scale(p,U))
            if (len(data)-1,len(data[0])-1)!=degree or min(map(min,data))<=Q(limit)*factor:
                raise ArithmeticError((low,high,label))
            print(low,high,label,degree,'all Bernstein coefficients >',limit)

if __name__=='__main__':
    verify('.85','.8575','.061','.00078')
    verify('.8575','.8725','.065','.00101')
    verify('.8725','.90','.074','.00169')
