"""One rational chord-interpolation test of mixed Ricci on 37/50<=t<=17/20, k<=3/2.
All inequalities use exact arithmetic. Python 3.9+ standard library.
"""
if not __debug__:
    raise RuntimeError('Use ordinary Python with assertions enabled.')
from collections import defaultdict
from fractions import Fraction as R
from itertools import product
from math import comb
from functools import cache


A=R(1,19);B=R(3,20);K=R(3,2)
# A Laurent polynomial in (a,b,k).
class Poly(dict):
    def __init__(self, v):
        if not isinstance(v,dict): v={(0,0,0): R(v)}
        super().__init__((i,s) for i,s in v.items() if s)
    def __add__(self,y):
        z=defaultdict(R,self)
        for i,v in Poly(y).items(): z[i]+=v
        return Poly(z)
    __radd__=__add__
    def __neg__(self): return Poly({i:-v for i,v in self.items()})
    def __sub__(self,y): return self+(-y)
    def __rsub__(self,y): return -self+y
    def __mul__(self,y):
        z=defaultdict(R)
        y=Poly(y)
        for (i,j,k),v in self.items():
            for (p,q,r),w in y.items(): z[i+p,j+q,k+r]+=v*w
        return Poly(z)
    __rmul__=__mul__
    def __pow__(self,n):
        if n<0:
            ((i,j,k),v),=self.items()
            return Poly({(n*i,n*j,n*k): v**n})
        return Poly(1) if n==0 else self*(self**(n-1))
    def __truediv__(self,y): return self*Poly(y)**(-1)
    def __rtruediv__(self,y): return self**(-1)*y

a,b,k=[Poly({tuple(int(i==j) for i in range(3)):R(1)}) for j in range(3)]
T=(a,b,b*k)
U=[1/v for v in T]
D=a*b*b*k
x=19*a

w=2*(k-1)
table=[[151,120,12,65,39,19,68,267],
       [153,164,10,7,33,33,39,559],
       [186,158,42,73,100,11,34,418],
       [206,210,38,28,84,49,46,575]]
g,u,v,n,h,j0,m,L=[((1-w)*((1-x)*p+x*q)+w*((1-x)*r+x*s))/100 for p,q,r,s in zip(*table)]
G=(g*b+R('0.4')*(B-b),(u+x*v)*b+R('0.2')*(B-b),(u-x*v)*b+R('0.2')*(B-b))
N=(n,Poly(1),(1+x*h)/k)
I=range(3)
C=[(i,(i+1)%3,(i+2)%3) for i in I]
V=[N[i]-G[i] for i in I]
J=[U[j]+U[l] for i,j,l in C]
P0=[]; P1=[]; P2=[]; Q0=[]; Q1=[]; Q2=[]
for i,j,l in C:
    GU=G[j]*U[l]+G[l]*U[j]
    NU=N[j]*U[l]+N[l]*U[j]
    P0.append(G[i]-G[j]-G[l]-NU)
    P1.append(G[i]/D-GU-N[j]-N[l])
    P2.append(N[i]*T[i]**2)
    Q0.append(-GU+N[i]*T[i]**2-N[j]-N[l])
    Q1.append(N[i]*T[i]**2/D-G[j]-G[l]-NU)
    Q2.append(G[i])
P=[P0[i]+P1[i]*T[i]+P2[i]*J[i] for i in I]
Q=[Q0[i]+Q1[i]*T[i]+Q2[i]*J[i] for i in I]
def extra(A,B):
    return [-(A[j]-A[l])*(T[j]-T[l])-(B[j]-B[l])*(J[j]-J[l]) for i,j,l in C]
PX=[P[j]+P[l]+4*V[i]+extra(P1,P2)[i] for i,j,l in C]
QX=extra(Q1,Q2)

c=b*k
Y=R('.83')-R('.12')*(k-1)
Z=R('.68')-R('.24')*(k-1)
J2=j0*(1-b);J3=j0*(1-c)/k
Mden=1-5*b*c
Mnum=b*c*(12+2*(a+b+c))
tests={}
den=1-5*k*B**2
tests['Y']=((1-Y**2)*(1+1/k)/B-4*Y**2-(1+k)*B)*den-4*k*B**2*(4*(2*Y+Y**2)+2*(A+(1+k)*B))
tests['Z']=((1-Z**2)*(1+2/k)/B-12*Z-3*(1+k)*B)*den-(6+18*k*B**2)*k*B**2*(4+8*Z+2*(A+(1+k)*B))

a11=P[0]+2*Z*(2*(1-a)*(1-c)*J2/c+4*(J2+J3))
off=(Poly(0),J2*(12-1/a-a-1/c-c),J3*(12-1/a-a-1/b-b))
l=2*V[2]-4*Z*J3
r=2*V[1]-4*Z*J2+R('.1')
s0=R('1.2')
tests['D1']=a11-m*x*(l+r)
tests['D2']=m*x*(P[1]-s0)-l
tests['D3']=m*x*(P[2]-s0)-r
taus=(R('3.4')-R('1.4')*x+R('1.6')*w, R('2.4')-R('1.8')*x)
for i,ta in enumerate(taus,1):
 z0=2*b*(1+k)*off[i]
 tests['A'+str(i+1)]=PX[i]+z0*ta
 tests['B'+str(i+1)]=(QX[i]+L)*ta+z0
tests['R1']=Q[0]*(1+Y)+4*(Z*V[1]+V[2])
tests['R2']=Q[2]*(1+Y)+4*(V[1]+Z*V[0])
for i in (1,2):
 tests['R'+str(i+2)]=(Q[0]-Q[i])*(Y+Z)+4*(V[i]-V[0])
points=((1,Y,Z),(1,Z,Y),(Z,1,1),(Z,1,Y),(Z,Y,1))
for i,X in enumerate(points,1):
 tests['F'+str(i)]=sum(Q[t]*X[t]**2+4*V[t]*X[l]*X[r] for t,l,r in C)-L*(1-Z)**2/3

# Identities for the estimates made by hand.
assert extra(P1,P2)[0]==(c-b)*((G[1]-G[2])*(1/D+1/a)+G[0]*(1/b-1/c)+1+1/k-(1+k)*N[2])
assert QX[0]==(k-1)/k*((G[1]-G[2])*(1+b*c)/b+N[0]*(k-1)-19*h*b*(1+k))
e0=R('.2')*(B/b-1)
assert Q[0]==(1+1/k)*(g-u+e0)+(1-1/k)*x*v+n*(a*a+a*a/b/b/k)-1-N[2]-a*(G[1]+G[2]+1/c+N[2]/b)
up2=(u+x*v-g+19*b*(2*v*k-h)-n*(k+1)-1-x*h)
up3=(u-x*v-g)+19*b*(k*h-2*v)-n*(1+k)-1
assert k*Q[1]==up2-e0+k*b*(b-G[0]-G[2])
assert Q[2]==up3-e0+c*(N[2]*c-G[0]-G[1])
def max_corner(poly):
 return max(sum(value*x0**i*y0**j*z0**l for (i,j,l),value in poly.items())
            for x0,y0,z0 in product((0,A),(R(3,37),B),(1,K)))
assert max_corner(up2)==R('-1.265') and max_corner(up3)==R('-.615')
def degree_two(poly,d):
 return Poly({e[:d]+(0,)+e[d+1:]:v for e,v in poly.items() if e[d]==2})
for poly,cx,ck in ((up2,R('.04')+R('.08')*w,R('1.2')-R('.08')*x),
                   (up3,R('.02')+R('.02')*w,R('1.22')-R('.20')*x)):
 assert max(i for i,j,l in poly)==max(l for i,j,l in poly)==2
 assert max(j for i,j,l in poly)==1
 assert degree_two(poly,0)==19**2*cx
 assert degree_two(poly,2)==19*b*ck-R('.16')-R('.26')*x

box=((R(0),A),(R(3,37),B),(R(1),K))
rho=tuple(R(i,50) for i in (1,3,7))

@cache
def sub_monomial(i,n,d):
    # [(center-radius*rho)+(radius-center*rho)t]^i (1-rho*t)^(n-i)
    left,right=box[d]
    mid,rad=(right+left)/2,(right-left)/2
    p,q=mid-rad*rho[d],rad-mid*rho[d]
    v=[R(0)]*(n+1)
    for u in range(i+1):
        for w in range(n-i+1):
            v[u+w]+=comb(i,u)*p**(i-u)*q**u*comb(n-i,w)*(-rho[d])**w
    return v

def regularize(poly):
    # Remove Laurent monomials and clear three positive denominators.
    low=tuple(min(c) for c in zip(*poly))
    deg=tuple(max(c)-l for c,l in zip(zip(*poly),low))
    coeff={tuple(m-r for m,r in zip(alpha,low)):v for alpha,v in poly.items()}
    for d in range(3):
        out=defaultdict(R)
        for alpha,v in coeff.items():
            for i,z in enumerate(sub_monomial(alpha[d],deg[d],d)):
                if z:out[alpha[:d]+(i,)+alpha[d+1:]]+=v*z
        coeff=out
    return coeff

def lower(poly):
    # Linear endpoint interpolation minus a single quadratic correction.
    if () in poly: return poly[()]
    minus,plus,corr=defaultdict(R),defaultdict(R),defaultdict(R)
    for exponent,v in poly.items():
        i,rest=exponent[0],exponent[1:]
        minus[rest]+=(-1)**i*v
        plus[rest]+=v
        for h in range(i-2,-1,-2):corr[(h,)+rest]+=v
    lo,hi=lower(minus),lower(plus)
    c=sum((abs(v) if any(exponent) else v) for exponent,v in corr.items())
    if 4*c<=abs(hi-lo):return min(lo,hi)
    return (lo+hi)/2-c-(hi-lo)**2/(16*c)

def verify_low():
    per_mille=[]
    for name,p in tests.items():
        poly=regularize(p)
        center=poly[0,0,0]
        if name[0] in 'DAB':
            poly={(j,l,i):v for (i,j,l),v in poly.items()}
        val=lower(poly)
        assert center>0 and val>center/200,name
        per_mille.append((1000*val)//center)
    assert len(tests)==18
    print('Mixed traces: 18 chord bounds / central values, in parts per thousand, rounded down:')
    print(' '.join(str(s)+'='+str(n) for s,n in zip(tests,per_mille)))


# Polarized real-imaginary block. Coefficients of P_ii Q_jj and P_jl Q_jl.
weights=(Poly(0),J2,J3)
Xdiag=[[Poly(0) for _ in I] for i in I]
Odiag=[Poly(0) for _ in I]
for i,t,l in C:
 H=weights[i]
 Xdiag[i][i]+=H*T[i]*(1+T[i]/D-J[i])
 Xdiag[t][t]+=H*(1-U[l])*(1-T[t])
 Xdiag[l][l]+=H*(1-U[t])*(1-T[l])
 Xdiag[t][l]-=4*H
 Xdiag[l][t]-=4*H
 Odiag[i]+=H*(8+(1-U[l])*(1-T[l])+(1-U[t])*(1-T[t]))
 Odiag[t]+=H*(T[i]*(1+T[l]/D-J[l])+(1-U[t])*(1-T[i]))
 Odiag[l]+=H*(T[i]*(1+T[t]/D-J[t])+(1-U[l])*(1-T[i]))
assert tuple(Odiag)==off
assert Xdiag==[[-2*(1-a)*(1-c)*J2/c,-4*J3,-4*J2],[-4*J3,Poly(0),Poly(0)],[-4*J2,Poly(0),Poly(0)]]
# Independent algebra checks for large k.
la=a/b
p=R('1.26')*k
hh=R('.26')*k+R('.85')*la
G=(b*p,b*p,b*hh);N=(Poly(0),Poly(0),Poly(1))
I=range(3)
C=[(i,(i+1)%3,(i+2)%3) for i in I]
V=[N[i]-G[i] for i in I]
J=[U[j]+U[l] for i,j,l in C]
P0=[]; P1=[]; P2=[]; Q0=[]; Q1=[]; Q2=[]
for i,j,l in C:
    GU=G[j]*U[l]+G[l]*U[j]
    NU=N[j]*U[l]+N[l]*U[j]
    P0.append(G[i]-G[j]-G[l]-NU)
    P1.append(G[i]/D-GU-N[j]-N[l])
    P2.append(N[i]*T[i]**2)
    Q0.append(-GU+N[i]*T[i]**2-N[j]-N[l])
    Q1.append(N[i]*T[i]**2/D-G[j]-G[l]-NU)
    Q2.append(G[i])
P=[P0[i]+P1[i]*T[i]+P2[i]*J[i] for i in I]
Q=[Q0[i]+Q1[i]*T[i]+Q2[i]*J[i] for i in I]
def extra(A,B):
    return [-(A[j]-A[l])*(T[j]-T[l])-(B[j]-B[l])*(J[j]-J[l]) for i,j,l in C]
PX=[P[j]+P[l]+4*V[i]+extra(P1,P2)[i] for i,j,l in C]
QX=extra(Q1,Q2)

dd=R('.26')-b*b*(hh+la*(R('2.26')+hh))
ee=hh+b*b*(la*(hh-2*p)-R('.26')*k*k*(1+la))
assert P[0]*b==P[1]*a==dd and P[2]*a==ee
assert PX[2]==R('.26')*(1+1/la)/b+4-b*(R('2.26')*(1+la)+8*hh)
assert PX[1]==(p/la+hh/k-1)/b+b*(k*k-k*hh-(8+la)*p)
assert PX[0]==(p+hh/k-1)/a+b*((k*k-k*hh-p)/la-8*p)
aa=(k-1)/la-R('1.85')-b*b*(p+hh)
cc=k*(k-1)/la+R('.85')*(1+la)-k-R('1.52')*b*b*k*k
assert Q[0]==aa*la and Q[1]==aa and Q[2]==cc
assert QX[2]==(1-la)**2/la
for i,idx in [(0,1),(1,la)]:
 l,j=(i+1)%3,(i+2)%3
 assert QX[i]+Q[l]+Q[j]-4*V[i]==-1-(p-hh)/k+4*p*b+b*b*(k*k-k*(p+hh)-2*idx*p)
def verify_high():
 c=R
 K=c('3.1')
 assert A/(c(1,9))<c('.475')<c('.69')**2 and A*B<c('.089')**2
 assert (1+c('.475')+2*c('.84')*c('.69'))<K*(1-2*c('.84')*c('.089'))
 assert c('2.25')<K*(1-2*c('.089'))
 assert 4*(-2*c('.23')+c('.23')**2)+2*(A+(1+K)*B)<0
 assert (4*(1-2*c('.23'))+2*(A+(1+K)*B))/(1-5*K*B**2)<c('5.4')
 assert (1+K)*B+4*K*B*B*c('5.4')<c('2.13')<1/(K*B)
 K=c('3.4');L=c('.65')
 assert A/c(3,37)<L<c('.807')**2 and A*c(1,9)<c('.077')**2
 assert 1+L+2*c('.795')*c('.807')<K*(1-2*c('.795')*c('.077'))
 assert 1+L**2+2*L<K*(1-2*c('.077'))
 assert c('.26')*K+c('.85')*L<c('1.44')
 assert 1-c('9.7')*A*B-K*(B*B+A*B)>c('.82')
 assert c('.26')-2*c('.089')-c('2.26')*A*B-c('1.44')*B*B>c('.031')
 assert 4*c('1.26')**2*K*(1+L)*B**2*A*B/(c('.82')*c('.26'))<c('.030')
 assert 4>B*(c('2.26')*(1+L)+8*c('1.44'))
 assert c('1.89')*(1/L-(8+L)*B**2)>1
 assert c('1.89')*(1-(1+8*L)*B**2)>1
 assert B*(2*K+2)<4
 assert c('3.4')*c(1,9)**2<c('3.1')*B**2 and c('4.4')/9<c('4.1')*B
 assert A*B<c('.008') and 1-c('9.7')*c('.008')-c('.07')-c('.025')>c('.82')
 assert c('.26')*c('.07')+c('.85')*c('.008')==c('.025')
 assert c('.26')-2*c('.089')-c('2.26')*c('.008')-c('.025')>c('.038')
 assert 4*c('1.26')**2*c('.07')*c('.008')*2/(c('.82')*c('.26'))<c('.034')
 assert c('1.89')*(1-9*B**2)>1 and 4>B*(2*c('2.26')+16)
 assert B*(2*c('4.1')+2)<4
 X=Poly({(1,0,0):R(1)})
 for row in [('.15','.475','3.1','.54','.23','.41','.15','.73','5.8'),
             ('1/9','.65','3.4','.63','.49','.76','2.7','.98','9.1'),
             ('3/37','1','4.1','.70','.60','4.74','1.4','.38','1.8')]:
  B0,L,K0,zm,zp,g0,dg,h0,dh=map(c,row)
  assert K0*B0*B0<c('.07') and K0*A*B0<c('.025')
  assert c('.26')*K0+c('.85')*L<2 and c('.74')*c('1.5')>c('.85')*L
  assert c('.5')/L-c('1.91')<0
  for r,z in [(c('1.5'),c('.5')/L-c('1.91')),(K0,0)]:
   assert (r-1)/L-c('1.85')-c('1.52')*B0*B0*r-c('.85')*A*B0>=z
  assert 2/L-1-c('3.04')*B0*B0*K0>0
  assert c('.75')/L+c('.85')*(1+L)-c('.1')-c('1.5')-c('1.52')*B0*B0*c('2.25')>c('.82')
  def omega(z):return ((1-z)/(1+z))**2
  def bounds(f,deg):
   assert all(i<=deg and j==l==0 for i,j,l in f)
   return f.get((0,0,0),0),f.get((1,0,0),0)+sum(min(x,0) for (i,j,l),x in f.items() if i>=2)
  # G in the variable 1-x.
  r=K0-(K0-c('1.5'))*X
  z=zp+(zm-zp)*X
  G=(1-5*r*B0**2)*((r+2)*(1-z*z)/B0-12*r*z-3*r*(1+r)*B0)-(6+18*r*B0**2)*r*r*B0**2*(4+8*z+2*(A+(1+r)*B0))
  # H in the variable x.
  r=c('1.5')+(K0-c('1.5'))*X
  z=zm+(zp-zm)*X
  om=omega(zm)+(omega(zp)-omega(zm))*X
  a0=(c('.5')/L-c('1.91'))*(1-X)
  c0=r*(r-1)/L+c('.85')*(1+L)-c('.1')-r-c('1.52')*B0*B0*r*r
  H=4*c0*(a0*(1+L*z*z)+4*(1-c('.26')*r*B0-c('.85')*A)*z)-(c('5.04')*r*B0*(1+z)+2*om)**2
  assert all(m>n for m,n in zip(bounds(G,4)+bounds(H,5),(g0,dg,h0,dh)))
 print('Large k: two univariate bounds on each of three entire upper strips passed.')

if __name__=='__main__':
 verify_high()
 verify_low()
