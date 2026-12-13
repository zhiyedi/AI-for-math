"""Small, exact certificates in the high-defect region. Python 3.9+ standard library."""
from fractions import Fraction as F
from math import lcm,isqrt
if not __debug__:
 raise RuntimeError("Run without -O; this verifier uses assertions.")
from itertools import product, permutations, combinations_with_replacement

def rationals(row): return tuple(F(q,1000) for q in row)
# T boundaries, T*, spectral test and row [L,R,k,beta,delta,alpha(1),slope,d].
CASES=[
 ((F(1,19),)*3,(F(1,9),F(1,9),F(3,7)),rationals((90,90,320)),
  rationals((1000,710,180)),
  [rationals((510,1000,650,800,500,140,80,1500))]),
 ((F(1,19),F(1,9),F(1,9)),(F(3,17),F(3,17),F(9,31)),rationals((100,150,250)),
  rationals((1000,730,190)),
  [rationals((460,1000,650,800,500,140,80,750))])]
I=range(3)
pairs=((0,0),(1,1),(2,2),(1,2),(0,2),(0,1))
index={tuple(sorted(t)):i for i,t in enumerate(pairs)}
pairs6=list(combinations_with_replacement(range(6),2))
CUBE=list(product(I,repeat=3))
W2=((2,0,0),(-1,4,-1),(0,0,2))
W3=((6,0,0,0),(-5,18,-9,2),(2,-9,18,-5),(0,0,0,6))
def terms(j):
 for h in CUBE:
  w=W2[j[0]][h[0]]*W2[j[1]][h[1]]*W2[j[2]][h[2]]
  if w:yield h,w
def spec(case):
 lo,hi,t0,v,rows=case
 a,b,c=hi; L=rows[0][0]
 k=b*c
 for m in (v,(1,F(1,4),F(1,4))):
  assert (1+k)*min(m)>=k*sum(m)
  d=[(3+1/k)*q-2*sum(m) for q in m]
  assert d[0]>0 and d[0]*d[1]>4*m[2]**2
  assert d[0]*d[1]*d[2]+16*m[0]*m[1]*m[2]>4*sum(x*y*y for x,y in zip(d,m))
  assert all(sum(d)-d[i]>=4*m[i] for i in I)
 assert 4*(-2*L+L*L)+2*sum(hi)<0
 assert min(F(3,4)*(1-L*L)/c+4*L*L,4)>F(5,4)*sum(hi) and L>F(1,4)
 _,w,u=v
 for A,B,C in set(permutations(hi)):
  x=(w-u)/A-(1-w)/C-(1+u)*B
  y=min(F(1),2*(L+u)/x) if x>0 else F(1)
  val=((w-u)*(y*y-L*L)/A+(1-u)*(1-L*L)/B+(1-w)*(1-y*y)/C
       -(w+u)*A-(1+u)*B*y*y-(1+w)*C*L*L-4*(y*L+w*L+u*y))
  assert val>0,(A,B,C,val)
def half(row):
 a,b,c,d=row
 m=a+3*b+3*c+d
 return [8*a,4*(a+b),2*(a+2*b+c),m],[m,2*(b+2*c+d),4*(c+d),8*d]
def positive(table,level=0):
 if min(map(min,table))>0:return 1
 assert level<16,(level,table)
 p,q=zip(*(half(row) for row in table))
 return sum(positive(list(zip(*piece)),level+1) for piece in (p,q))
def scalar(case,row):
 lo,hi,*_=case
 a,b,c=hi
 L,H,k,beta,delta,al,ah,d=row
 n=0
 for A,B,C in set(permutations(hi)):
  def f(i,j):
   z=L+(H-L)*i/3;y=z+(1-z)*j/3;alpha=al+ah*(1-y)
   g=4*(y+z+y*z)+2*(c+b*y*y+a*z*z)
   h=3*y*z-(y-z)**2-y*(1-z)**2-z*(1-y)**2+lo[0]**2*(1+y**3+z**3)
   e=((y-z)*(y*y-z*z)/A+(1-z)*(1-z*z)/B+(1-y)*(1-y*y)/C
      -(y-z)*A-(1-z)*y*y*B-(1+y-2*z)*z*z*C-4*z*((1-z)*y+y-z))
   return h+delta*e-alpha*g
  table=[[f(i,j) for j in range(4)] for i in range(4)]
  for _ in range(2):
   table=list(zip(*[[sum(a*b for a,b in zip(ww,v)) for ww in W3] for v in table]))
  n+=positive(table)
 return n

def diag(x):return [[x[i] if i==j else 0 for j in I] for i in I]
Id=diag([1,1,1])
def tr(A):return A[0][0]+A[1][1]+A[2][2]
def add(*terms):
 return [[sum(q*M[i][j] for q,M in terms) for j in I] for i in I]
def mul(A,B):
 return [[A[i][0]*B[0][j]+A[i][1]*B[1][j]+A[i][2]*B[2][j] for j in I] for i in I]
def cof(A):
 return [[A[(i+1)%3][(j+1)%3]*A[(i+2)%3][(j+2)%3]
         -A[(i+1)%3][(j+2)%3]*A[(i+2)%3][(j+1)%3] for j in I] for i in I]
def Polar(A,B):return add((1,cof(add((1,A),(1,B)))),(-1,cof(A)),(-1,cof(B)))
def CF(U,B):
 return [[(-U[3-i-j][3-i-j]*B[j][i] if i!=j else
           sum(U[k][k]*B[3-i-k][3-i-k] for k in I if k!=i)) for j in I] for i in I]
basis=[[[int((i,j)==(a,b) or (i,j)==(b,a)) for j in I] for i in I] for a,b in pairs]
def pair(A,B):return sum(A[i][j]*B[i][j] for i in I for j in I)
def value(L,t,S,P):
 # t and S are scaled by L. Return D*L^4 times the coefficients.
 T=diag(t); W=cof(T); J=add((tr(W),Id),(-1,W))
 d=t[0]*t[1]*t[2]
 PT=mul(P,T); PTP=mul(PT,P); P2=mul(P,P)
 E=add((L*d,P2),(L**3,PTP),(-L*d,CF(Id,P2)),(-L,CF(W,PTP)),(4*L*d,cof(P)))
 B=mul(mul(P,J),P)
 H=add((1,mul(mul(T,B),S)),(1,mul(mul(S,B),T)),(-1,mul(mul(S,B),S)),
       (-d,CF(Id,PTP)),(-L**2,CF(W,P2)),(-4*L*d,cof(P)))
 out=[]
 for Q in basis:
  PQ,QP=mul(P,Q),mul(Q,P)
  PTQ,QTP=mul(PT,Q),mul(mul(Q,T),P)
  G=add((d,mul(PQ,T)),(L**2,mul(PTQ,T)),(-L,mul(mul(Q,J),PT)),
     (L*d,CF(Id,PQ)),(-d,CF(Id,QTP)),(-L**2,CF(W,QP)),(L,CF(W,PTQ)),(-4*L*d,Polar(P,Q)))
  out.extend([pair(E,Q),pair(H,Q),pair(P,G),tr(P)*tr(G)])
 return out
def polar(f):
 V=[f(P) for P in basis]
 for i,j in pairs6:
  if i==j:yield [2*a for a in V[i]]
  else:yield [x-u-v for x,u,v in zip(f(add((1,basis[i]),(1,basis[j]))),V[i],V[j])]
def grid(case):
 lo,hi,ts,*_=case
 return {h:tuple(x+(y-x)*i/2 for x,y,i in zip(lo,hi,h)) for h in CUBE}
def det(t):return t[0]*t[1]*t[2]
def controls(case):
 pts=grid(case)
 L=lcm(*(q.denominator for r in [*pts.values(),case[2]] for q in r))
 S=diag([int(q*L) for q in case[2]])
 V={}
 for h,t in pts.items():
  u=[int(q*L) for q in t]
  V[h]=[x for v in polar(lambda P:value(L,u,S,P)) for x in v]
 out={}
 for h in CUBE:
  D=2*L**4*sum(w*det(pts[g]) for g,w in terms(h))
  assert D>0 and D.denominator==1
  B=[0]*len(V[h])
  for g,w in terms(h):
   B=[x+w*y for x,y in zip(B,V[g])]
  out[h]=[F(v,D) for v in B]
 return out
def correction(case,row,h,z,j,mode):
 lo,hi,_,_,_=case; A,B,C=lo; a,b,c=hi
 L,H,k,beta,delta,al,ah,d=row
 mu=L/(4*(1+2*L)+2*(c+b+a*L*L))
 pts=grid(case)
 num=[F(0)]*3;den=0
 q=1-(1-z)*int(j==2) if mode==0 else z+(1-z)*int(j==2)
 q2=1-(1-z)*int(j==1) if mode==0 else z+(1-z)*int(j==1)
 omega=1-(1-(12+2*(a+b+c))*mu)*(q-L)/(1-L)
 for g,w in terms(h):
  x,y,r=pts[g]
  v=d*(r-C)/(c-C)
  den+=w*det(pts[g])
  for i,t in enumerate([y,x,x]):
   num[i]+=w*mu*(1-c*(y+4*t))*(2*v*(r*q-y+(y-x)*(1-q2))-v*v*t*omega)
 return [p/den for p in num]

def tau(x,y):
 if x<=y:return F(0)
 q=x*y*10**12
 return x+y-2*F(isqrt(q.numerator//q.denominator),10**6)
def model(case,row,z,mode):
 a,b,c=case[1]
 L,H,k,beta,delta,al,ah,d=row
 alpha=al+ah*(1-z)*mode
 ell=1-2*k+3*k*k
 y=1 if mode==0 else z
 g=4*(y+z+y*z)+2*(c+b*y*y+a*z*z)
 x=beta**2*g*ell
 y0=alpha*(1/(b*c)-5)
 tz,t0=tau(x/z,y0),tau(x,y0)
 assert tz>=t0
 if z==1 or mode==1:t0,t2=tz,0
 else:t2=(tz-t0)/((1-z)*ell)
 def n2(P):
  N=add((k*tr(P),Id),(-1,P))
  return [pair(mul(N,N),Q) for Q in basis]
 return alpha,t0,t2,[[x/2 for x in v] for v in polar(n2)]
def matrix(case,row,z,mode,h,raw,pars):
 # mode=0: Q=I-(1-z)ww'; mode=1: Q=zI+(1-z)ww'
 L,H,k,beta,delta,al,ah,d=row
 alpha,t0,t2,S=pars
 value,sign=(1,z-1) if mode==0 else (z,1-z)
 adj=[correction(case,row,h,z,j,mode) for j in I]
 M=[[F(0)]*18 for _ in range(18)]
 for l,(i,j) in enumerate(pairs6):
  ei=raw[24*l:24*(l+1):4]
  Hi=raw[24*l+1:24*(l+1):4]
  cg=raw[24*l+2:24*(l+1):4]
  trpg=raw[24*l+3:24*(l+1):4]
  X=(alpha-delta*z)*sum(ei[:3])-t2*sum(S[l][:3])
  if i==j:X-=t0*(1+int(i>2))
  Y=[delta*e+h0+2*beta*(f-k*t)+t2*s for e,h0,f,t,s in zip(ei,Hi,cg,trpg,S[l])]
  X+=value*sum(Y[:3])
  for r,s in product(I,repeat=2):
   idx=index[tuple(sorted((r,s)))]
   q=sign*Y[idx]/(1+int(r!=s))
   if r==s:
    q+=X
    if i==j:q+=sum(adj[r][v] for v in set(pairs[i]))
   M[3*i+r][3*j+s]=M[3*j+s][3*i+r]=q
 return M

# Complete squares in the three diagonal entries, leaving only scalar tests.
def quad(v,A,w):
 return sum(v[i]*A[i][j]*w[j] for i,j in product(I,repeat=2))
def det3(A):
 return sum(A[0][i]*cof(A)[0][i] for i in I)
def positive3(A):
 assert A[0][0]>0 and A[0][0]*A[1][1]>A[0][1]**2 and det3(A)>0
def coefficients(M):
 D=[[[M[3*a+i][3*b+i] for b in I] for a in I] for i in I]
 v={}
 for i in I:
  positive3(D[i])
  for j in range(i):
   t=6-i-j  # index of P_ij in the symmetric basis
   sigma=[M[3*a+i][3*t+j]+M[3*a+j][3*t+i] for a in I]
   C=add((1,D[i]),(1,D[j]))
   d=det3(C)
   v[i,j]=v[j,i]=[sum(x*y for x,y in zip(r,sigma))/d for r in cof(C)]
 return D,v
def audit(M):
 # The indices below use 0,1,2. Check that no coefficient was omitted.
 sig=[q^(1<<a) for q in (0,0,0,6,5,3) for a in I]
 assert all(not M[i][j] or sig[i]==sig[j] for i in range(18) for j in range(18))
 D,v=coefficients(M)
 def a(i,j):return 3*(6-i-j)+j
 def r(i):return 3*(3+i)+i
 lower=None
 for i in I:
  j,k=(i+1)%3,(i+2)%3
  u=M[a(i,j)][a(i,j)]-quad(v[i,j],D[i],v[i,j])
  t=M[a(i,k)][a(i,k)]-quad(v[i,k],D[i],v[i,k])
  w=M[r(j)][r(j)]*M[r(k)][r(k)]
  s=M[a(i,j)][a(i,k)]+M[r(j)][r(k)]-quad(v[i,j],D[i],v[i,k])
  assert min(u,t,M[r(i)][r(i)])>0
  # |s| < sqrt(u*t) + sqrt(w)/2
  x=s*s-u*t-w/4
  assert x<=0 or x*x<u*t*w
  lower=min(lower,u,t,M[r(i)][r(i)]) if lower is not None else min(u,t,M[r(i)][r(i)])
 return lower
if __name__=='__main__':
 for n,case in enumerate(CASES):
  spec(case)
  raw=controls(case)
  for row in case[-1]:
   count=scalar(case,row)
   assert count==(7,20)[n]
   least=[]
   for z,mode in product(row[:2],(0,1)):
    if z==1 and mode==1:continue
    pars=model(case,row,z,mode)
    bound=min(audit(matrix(case,row,z,mode,h,raw[h],pars)) for h in CUBE)
    least.append(bound*1000//1)
    print("AB"[n],"pieces",count,"spectrum",1,1 if mode==0 else z,z,
          "lower * 1000, floor =",bound*1000//1,flush=True)
   assert least==([1975,4907,5150],[7004,6051,11862])[n]
