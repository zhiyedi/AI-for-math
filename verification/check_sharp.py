"""Scalar inequalities for the two upper strips of the ordered defect simplex.
No data or external libraries. Decimals are rational; sqrt is rounded outwards.
"""
from fractions import Fraction as F
from math import isqrt
from collections import Counter

if not __debug__:
    raise RuntimeError("Assertions must be enabled.")

R = 10**8
def up(x):
    return F(-((-x*R)//1),R)
def dn(x):
    return -up(-x)
def lo(x):
    assert x>=0
    return F(isqrt((x*R**2)//1),R)
def hi(x):
    return lo(x)+F(1,R)
def pos(x):
    return max(F(0),x)

def phase(H,s,y,e,E,I,N,S):
    # TE4 with the remaining free scalar n=(1-X)M/p.
    # Exclude z by upper bounding a concave quadratic on the interval of n.
    def ruled(z):
        c=E-2*y*z
        d=pos(1-2*z)
        n=min(N,pos(H/(4*s*s)-c/(2*d))) if d else F(0)
        val=pos(H-2*s*s*n)*pos(c+d*n)
        return (F('1.99')*y)**2*((2-S)*z-S/2) > 5*val/2+5*e*I*I
    if not ruled(F(1)):return F(99)
    a,b=F(0),F(1)
    for _ in range(10):
        c=(a+b)/2
        if ruled(c): b=c
        else:a=c
    return F(1,2)+b

def bound(s,L,U,h,H,l,u,large,niter):
    e=1-s*s
    k0=F('1.5')/(1+s)
    assert h>=L-e*k0 and H<=U
    k=k0
    M=F(9)
    C=F('1.415')
    ceta=F(99)
    w=F(99)
    sig=F(1)
    Q=U
    for it in range(niter):
        # Bounds for t, r, B, p_0, tr, delta and p_0 d_t.
        b=min(U-h,e*k)
        t=min(U,H+b)
        if t<L:return 'domain'
        r=max(h-b,L-2*b)
        Bmin=max(h*h,(L*L+r*r)/2)
        Bmax=min(t*t,H*H+b*b)
        if Bmin>Bmax:return 'domain'
        p=1-Bmax
        P=1-Bmin
        beta=h*h-b*b
        assert beta>0
        d=min(2*H*b/p,1-(1-t*t)/P)
        J=1/(1-d*d)
        D=1/(1-d)
        dt=1/(1-t*t)
        dr=1/(1-H*H)
        Y=(1+d)*(1+e)
        G=2*(1+d)+e*pos(-3*(1+d)+2*dt+2*H*(1-beta)*t*dt/p)
        # H is the upper endpoint for h. A is an upper bound for
        # p_0 |H_11| before subtracting the terms in M and Im(a).
        A=up(2*J+F('1.415')*d*J*C-2*s*l)
        if A<0:return 'axis'
        M=min(M,up(A*P/(2*s*s*(1-t))))
        u=min(u,up(l+A/(2*s)))
        K=dn(2*Bmin-J*C*C/4)
        Kp=up(2*(J-p)+F('1.415')*d*J*C)
        Z=up(2*u+Y*M-K)
        if Z<0:return 'trace'
        c1=(1+d)*(u+M+dt*e*M)/(F('1.414')*p)
        uc=(1+d)*M+2*d*(u+M+e*dt*M)+e*dt/p*(1+t*t+2*t*H*H)*M
        den=F('2.828')*p-e*F('1.415')*(J-p)
        assert den>0
        # Combine the two diagonal trace-free terms before taking the norm.
        if not large and C<=F('.38'):
            sm=u+M*(1+e*dt)
            rem=hi(max(J-l,sm-1)**2+4*J*sm*(Q/h)**2)+F('.26')*J*C*C
            uc-=2*d*pos(sm+J-rem)
        ceta=min(ceta,up(c1),up((Z+uc+2*d*J)/den))
        C=min(C,up(e*ceta))
        if C>F('.38'):continue

        # Projected mixed column, followed by the Schur complement in Im(a).
        mn=lo(1-C/F('1.414'))
        mx=hi(1+C/F('1.414'))
        dl=F('.39')*C
        g=hi(dt)
        g0=1/hi(1-r*r)
        j=lo(1-t*t)
        j0=hi(1-r*r)
        sp=(1+s)/2
        comm=4*b*H*dt*hi(dr)*min(mx,Q/h+F('.36')*C)
        Lp=dn(sp*(j*mn-(j0-j)*dl))
        Lq=sp*t*t*lo(dt)*mn
        Lq+=(g0*mn-(g-g0)*dl-comm)/2
        L4=g*g*hi(dr)*(1-r*r)*t*t
        if large:
            Lq-=j0*mx+L4*mx/2
        else:
            x0=lo(pos(1-(Q/h)**2))
            Lq+=j*(1-sig)*mn-(j0-j)*dl
            Lq+=max(-L4*mx,beta*j*(1-sig)/P-L4*(2*hi(2*(1-x0))+dl))/2
        uv=max(t*((1-beta)*g+j0/2),t*(1+H*H)*g-s*r*j/2)
        d0=dn(min(2*Lp,Lp+e*Lq-e/p*(j0/2+uv)*hi(u)))
        v=up(e*g/lo(p*s))
        c=up((1-beta)**2*u/p)
        d1=dn(d0-v*hi(c))
        if d1>0:
            a=dn(s*s*(1-d)-(1-s+(1-s)**2/2)/p)
            assert a>0
            b0=e*(2*u-K)
            y0=e*Y+v*v
            m0=A+c
            z0=d0
            if v*(A+c)<=d0*lo(c):
                m0=A
                y0=e*Y
                z0=d1
            ax=m0*y0-a*b0-z0*z0
            disc=ax*ax+4*a*y0*m0*b0
            if disc<0:return 'column'
            M=min(M,up((ax+hi(disc))/(2*a*y0)))
            if M<0:return 'column'

        # Both phase branches.
        W=up(2*u+Y*M)
        Z=W-K
        if Z<0:return 'trace'
        lam=4*(1-F('.13')*C*C-F('.708')*C)/(1+d)
        assert lam>0
        sig=min(sig,up(e*W/(lam*Bmin)))
        if large:
            E=up(F('.51')*P*C*C+2*Kp+F('2.83')*b*D*t*C)
            f=4-2*sig-e
            z=2*(2-sig-e)
            if E<f*l:return 'phase'
            u=min(u,up(E/f))
            M=min(M,up((E-f*l)*P/(z*(1-t))))
            assert H*(1+(2*b*b+2*(1-s)*H/s)/p)<=1
            gain=2*(h-b*d)-F('1.415')*(b+H*d)*J*C
            drift=2*k0*(1-beta+2*(1-s)*H)*J*F('1.415')*C
            yn=lo(1-sig/2)
            ys=4*s*r*(p+1+r*r)/(1+d)
            cost=4*e*u/(ys*yn**2)+4*hi(u)*F('.36')*C/yn
            v0=2+2*H*(1+2*b*b/p)
            a1=min(v0*u+G*M,v0*E/f+pos(G-v0*z/f*(1-t)/P)*M)
            if a1-K+drift+cost<gain:return 'negative'
            continue

        # Full traceless part and imaginary part of the first axis.
        fee=up(e*t*t*Kp/(1-s*t))
        H3=up(H*(J-p)+b*d*J)
        B3=up(b*(J-p)+H*d*J)
        tq=2*hi(1+2*sig)
        ql=F('2.828')*(2-sig)-F('.74')*C*C-e/p*((F('1.415')*H3+B3*C)/h+F('1.415')*u/p*(1-beta))
        if ql<=0:continue
        qr=(2*u+G*M-K+fee+H3*C+F('1.415')*(B3+u/p*2*H*H*b))/p
        qr+=(tq*H+F('1.02')*e/p*hi(u))*ceta
        qe=up(qr/ql)
        Q=min(Q,up(e*qe))
        k=min(k,qe)
        by=min(b*Q/h,Q*Q/(2*lo(beta)))
        E=up(F('.51')*P*C*ceta+F('1.415')*d*J*ceta+4*D*(Q*qe+2*H*H*dr*b*k))
        I=8*H*H*J/p*(min(k*Q,H*Q*qe/(2*lo(beta)))+k*H*F('.13')*C*C)
        I=up(I+ceta/F('1.414')*(4*H*Q+2*d*D*t*t)+H*H*u/p)
        if l==0:continue
        N=up(M*(1+t)/p)
        w=min(w,phase(A,s,l,e,E,I,N,sig))
        sig=min(sig,up(e*w))
        if w>2 or l<F('.10'):continue

        # The signed trace. The baseline is concave or decreasing in h.
        if l>u:return "axis"
        assert u<2 and H<1
        base=min(2*(1-z)*(2*(1+z)*lo(l)-l-z) for z in (h,H))
        a0=lo(1-F('.13')*C*C)
        tail=G*M+J*C*C/4+fee+F('1.415')*tq*ceta*Q
        tail+=4*P*hi(u)*(1-a0*lo(1-d*d))+4*b*b*hi(u)
        tail+=2*by*(J-p+2*H*H*J/p)+F('1.415')*C*hi(B3*B3+(H3*Q/h)**2)
        tail+=4*w*P*by+2*u/p*(2*b*b*H+(1+H*H)*by)
        e3=J*d*d+b*d*J/h
        e2=2*P*(w-F('.5'))+sig*pos(u-Bmin)+e3
        d0=max(1-u+e2,u-1+sig*pos(Bmax-l))
        sq=2*e*(w-F('.5'))*(Bmax+e3+u)**2
        tail+=2*H*(hi(d0*d0+sq)-1+u)
        if tail<base:return 'positive'
    return None

def check(s,L,U,large,niter=9):
    stats=Counter()
    def visit(h,H,l,u,dep):
        res=bound(s,L,U,h,H,l,u,large,niter)
        if res is not None:
            stats[res]+=1
            return dep
        assert dep<17,(s,L,U,large,h,H,l,u)
        if F('.28')*(u-l)>H-h:
            a=visit(h,H,l,(l+u)/2,dep+1)
            b=visit(h,H,(l+u)/2,u,dep+1)
        else:
            a=visit(h,(h+H)/2,l,u,dep+1)
            b=visit((h+H)/2,H,l,u,dep+1)
        return max(a,b)
    d=visit(L-F('1.5')*(1-s),U,F(0),F('1.8'),0)
    print(s,L,U,large,sum(stats.values()),d,dict(stats),flush=True)

if __name__=='__main__':
    for s,L,U in [(F('.95'),F('.50'),F('.65')),(F('.97'),F('.65'),F('.74'))]:
        for large in (True,False):
            check(s,L,U,large)
