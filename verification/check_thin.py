"""Optional rational arithmetic checks for TL1--TL4 and TE1--TE6.
Only Python's standard library is needed. Every root uses explicit
lower and upper bounds verified by squaring. The proofs do not require
this script. Run without -O.
"""
from fractions import Fraction as F
from math import isqrt
if not __debug__:
    raise SystemExit("Run without -O")

def lo(x):
    x = F(x)
    n = 10**10
    m = isqrt(x.numerator*n*n//x.denominator)
    assert (F(m,n))**2 <= x < (F(m+1,n))**2
    return F(m,n)

def hi(x):
    return lo(x) + F(1,10**10)

def check(high):
    # Each pair gives the bound for t in [.50,.65], followed by [.65,.74].
    # t, r and p refer here to the upper t, lower r and lower p_0.
    def v(x, y):
        return y if high else x
    t,r,b,e = v(F('.65'),F('.74')),v(F('.47'),F('.62')),F('.015'),F('.0199')
    p,pp,B,B1 = 1-t*t,v(F('.765'),F('.597')),v(F('.235'),F('.403')),v(F('.423'),F('.548'))
    d,dc,dt,dr = v(F('.034'),F('.0491')),v(F('.0681'),F('.099')),v(F('1.036'),F('1.052')),v(F('.967'),F('.953'))
    E,K,HH,A,C0,S,l = v(F('.0024'),F('.005')),v(F('.049'),F('.071')),v(F('2.003'),F('2.005')),v(F('1.14'),F('1.07')),v(F('.048'),F('.068')),v(F('1.015'),F('1.017')),v(F('1.75'),F('2.23'))
    c0,c,C = v(F('.76'),F('.78')),v(F('.76'),F('.75')),v(F('.027'),F('.034'))
    assert 2*t*b/p <= d and 2*d/(1-d*d)<=dc
    assert 1/(1-d)<=dt and 1/(1+d)>=dr
    assert 2*d*d/(1-d*d) <= E and dc/lo(2)<=K and 2+E<=HH
    assert (1+d)*(1+e/p)/lo(2)<=c0
    assert 2*F('.99')**2*(1-t)/(p+2*t*b) >= A
    S0 = v(F('1.82'),F('1.97'))
    assert (HH+K*hi(2))/A <= S0 and c0*e*S0/p < C0
    assert (HH+K*C0)/F('1.98') <= S and hi(S)/p<=l
    k,g,a,D = v(F('.759'),F('.672')),v(F('.85'),F('.75')),v(F('4.407'),F('5.51')),v(F('.60'),F('.42'))
    assert k <= lo(p) and (1+(1+t)*(1+t*t))/lo(p) <= a
    assert 4*t*b/p**2*hi(1+C0/lo(2)) < v(F('.121'),F('.223'))
    assert 1-F('.36')*C0-v(F('.121'),F('.223')) >= g
    assert k*(1-F('.36')*C0)+e*(g-a*l) >= D
    H,U,m,u,eps = v(F('2.008'),F('2.011')),v(F('1.06'),F('1.08')),v(F('.056'),F('.113')),v(F('.254'),F('.60')),v(F('.002'),F('.003'))
    assert HH+K*C0 <= H <= F('1.98')*S and K*C0 < v(F('.003'),F('.005'))
    assert e/D**2<=m and (1+d)*(1+e)<=U
    assert 2*F('1.98')*m/(1-H*m*U)<=u and 0<H*m*U<1
    y0,M,nu = B-eps,v(F('.04'),F('.058')),v(F('.067'),F('.084'))
    assert u*(S-y0)**2/4<M and u*(S-y0)<1
    z = u*(hi(S)-lo(y0))**2
    assert z < v(F('.071'),F('.085')) and z/(1+z)<nu
    assert (1+d)*(1+e*nu/p)/lo(2) <= c and c*e*S/p < C
    assert 1-F('.13')*C*C-C/lo(2) >= v(F('.98'),F('.975'))
    print("TE1" if high else "TL1", "OK")
    F1,F2,F3,F4,F5 = v(F('.075'),F('.13')),v(F('4.144'),F('4.21')),v(F('3.46'),F('5.80')),v(F('3.79'),F('3.71')),v(F('.375'),F('.42'))
    assert c*(F('.51')*C+F('.708')*dc/p)<F1 and 4*dt<=F2
    assert 2*F2*t*t*F('.754')**2/p<F3 and 4*dr*v(F('.98'),F('.975'))>=F4
    assert F1+F3*e/y0<F5
    for u0 in (F('.05'),F('1.98')):
        assert ((1-nu)*(2*u0-e)-F5*e)*(2-u0)>F2*2*e/F4
    Yn,Mn,An = v(F('1.056'),F('1.072')),v(F('.014'),F('.030')),v(F('.24'),F('.322'))
    assert (F1*e*S/B+F2+F3*e*e/B)/(2*F('1.98')-e) < Yn
    assert u*(S-y0)*(Yn-1+eps/B)<Mn
    assert 2*Yn+U*Mn-F4/2<An
    v1,v2,v3,v4,v5 = v(F('.164'),F('.137')),v(F('3.20'),F('4.28')),v(F('1.21'),F('1.39')),v(F('1.304'),F('1.482')),v(F('.066'),F('.072'))
    assert F('1.508')*v(1,F('.597'))*(dc*(1+C/lo(2))+hi(2)*C)<v1
    assert 4*F('.99')*dr*r*(p+1+r*r)>v2
    assert 1+d+e*(2*t*t+2*t+t*t*(1+t*t))/p**2<v3
    assert 2*t*(1+2*b*b/p)<v4
    assert 4*S*e/(v2*F('.99'))+4*hi(S)*F('.36')*C/lo(F('.99'))<v5
    assert An+v3*Mn+v4*Yn < v(F('1.65'),F('1.96'))
    # B/r = t + (t-r)^2/(2r).
    assert t+F('.03')**2/(2*r) < v(F('.70'),F('.78'))
    assert (v(F('1.65'),F('1.96'))*v(F('.70'),F('.78'))-2*dr)*r+v1+v5<0
    print("TE2" if high else "TL2", "OK")
    q,Q = v(F('.66'),F('.71')),v(F('.024'),F('.032'))
    left = 2*lo(2)*F('1.95')-F('.74')*C*C-F('1.42')*(1+t*t)*e*l*l
    right = 2+(v(F('2.27'),F('2.50'))-2)*nu+c*(F('2.97')*t+F('1.02')*e*l)
    assert U+v3<=v(F('2.27'),F('2.50'))
    assert left>v(F('5.38'),F('5.29')) and right<v(F('3.53'),F('3.73'))
    assert right/left<q and q*e*S/p<Q
    if high:
        assert F2*q*q*e/p**2<F('.207') and (1+t)/p<F('3.85') and F3*e<F('.116')
        assert F('.13')+F('.207')*F('2.10')+F('3.85')<F('4.42')
        assert 2-F('.01')**2*t*t/(F('.99')*p)>F('1.99')
        assert 8*t*t/(p*(1-d*d))<F('9.8')
        assert hi(e)*(F('9.8')*F('.754')*(Q+t*F('.13')*C*C)+(c*S/p/lo(2))*(4*t*Q+2*F('.052')*t*t)) < F('.061')
        assert hi(e)*t*t/p < F('.172')
        assert 2*(HH+K*C)/F('.8')<F('5.04')
        check_cubics()
    else:
        assert 1-nu*(1-(1-t)/(p+2*t*b))>F('.971')
        assert (1+t)/(2*p)<F('1.43') and F1/(2*F('.971'))<F('.040')
        assert F2*q*q*e/p**2/(2*F('.971'))<F('.060') and F3*e/2<F('.036')
        a1=F('1.43')*u
        assert S*y0==F('.236495') and S+y0==F('1.248')
        assert a1*F('1.248')+F('.040')+F('.060')*M-2*lo((a1-F('.060'))*(a1*F('.236495')-F('.036')))<F('.26')
        assert hi(F('.52')*e)<F('.102')
    print("TE3--TE5" if high else "TL3", "OK")
    w=v(F('.76'),F('.745'))
    assert 2*hi(2*(1+e*w*2))*c*q*e/p < v(F('.051'),F('.070'))
    assert e*t*t*(2*B1+E+K*C)/(1-t) < v(F('.023')-F('.049')*C,F('.0465'))
    assert K*C < v(F('.003'),F('.0025'))
    assert 4*pp*hi(S)*(1-lo(1-F('.13')*C*C)*lo(1-d*d)) < v(F('.003'),F('.0033'))
    H3,B3,Y = v(F('.0013'),F('.0026')),v(F('.032'),F('.047')),v(F('.050'),F('.051'))
    assert (t*d*d+d*b)/(1-d*d) < H3
    assert b*dt*(3*t*t+2*t**4/p)<B3 and  Q/(r+F('.015'))<Y
    assert 2*H3+2*B3*Y+C*hi(2)*hi(B3**2+(t*B1+H3)**2*Y**2)<v(F('.0074'),F('.0126'))
    assert 4*w*pp*b*Y<v(F('.0018'),F('.0014'))
    assert 2*S*(2*b*b*t+(1+t*t)*b*Y)/p<v(F('.0049'),F('.0069'))
    assert eps/(lo(y0)+r+F('.015'))<v(F('.0022'),F('.0024'))
    if high:
        assert F('2.97')*c*q*e/p < F('.070')
        assert t*B1+H3 < F('.409')
        assert 4*F('.635')*(1-F('.635')**2)<F('1.52')
        assert F('.0025')+F('.0465')+F('.0033')+F('.0126')+F('.0014')+F('.0069')<F('.080')
        assert F('.60')*(F('1.017')-F('.47')+F('.003'))**2/4<F('.046')
        for y,Z,T,m0,s0,rhs,h0,lhs in [
                (F('.75'),F('.245'),F('.016'),F('.058'),F('.808'),F('.70'),hi(F('.47')),F('.71')),
                (F('.75'),F('.200'),F('.016'),F('.046'),F('.796'),F('.60'),F('.74'),F('.65')),
                (S,F('.160'),F('.034'),F('.058'),S,F('.67'),F('.74'),F('.78'))]:
            R=F('2.50')*m0+F('.080')+F('.070')*s0*s0+F('1.52')*Z+F('1.48')*(T+F('.02')*Z*(y+F('.548'))**2/(1-y+F('.9048')*Z+T))
            L=(h0-F('.0024') if y<=F('.75') else lo(F('.75')))
            assert R<rhs<lhs<2*(1-h0)*(2*(1+h0)*L-L*L-h0)-F('.0005')
    else:
        assert 8/(3*lo(3))<=F('1.55') and F('.0074')+F('.0018')+F('.0049')<F('.015')
        for y,T,s0,rhs in [(F('.75')**2,F('.016'),F('.75')**2+F('.04'),F('.71')),(S,F('.031'),S,F('.83'))]:
            assert F('2.27')*M+F('.041')+F('.051')*s0*s0+F('.403')+F('1.30')*(T+F('.102')*(y+B1)) < rhs
        for h0 in (F('.485'),F('.65')):
            L=h0-F('.0022')
            assert 2*(1-h0)*(2*(1+h0)*L-L*L-h0)-F('.0005')>F('.73')
        assert 2*(1-t)*(2*(1+t)*F('.75')-F('.75')**2-t)-F('.0005')>F('.88')
    print("TE6" if high else "TL4", "OK")

def check_cubics():
    # Four evaluations recover the exact polynomial of degree at most 3.
    for B,z,c,p0,p1,p2 in [
            (F('.403'),F('.245'),F('.51'),F('.018'),-F('.037'),F('6.13')),
            (F('.470'),F('.200'),F('.56'),F('.0065'),-F('.050'),F('5.90')),
            (F('.403'),F('.160'),F('.75'),F('.010'),F('3.18'),F('.50'))]:
        def P(u):
            y=c+u
            M=F('.60')*(F('1.017')-y)*(y-B+F('.003'))
            E=F('.13')*y+F('.207')*y*y+F('.116')+F('4.42')*M
            A=F('5.04')-F('4.95')*y
            return z*((F('1.99')*y)**2*F('1.95')+2*y*A)-((F('1.99')*y)**2*F('.025')+A*E+5*(F('.061')+F('.172')*y)**2)
        h=(P(1)-P(-1))/2
        a0=P(0)
        a2=(P(1)+P(-1))/2-a0
        a3=(P(2)-a0-4*a2-2*h)/6
        a1=h-a3
        assert a3== -F('12.10275') and a0>p0
        assert a2+(F('1.017')-c)*a3>p2 and a1>p1
        if c<F('.75'):
            assert a1<0 and p1*p1<4*p0*p2
        else:
            assert p1>=0
check(False)
check(True)
