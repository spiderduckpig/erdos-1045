# /// script
# requires-python = ">=3.13"
# dependencies = []
# ///
"""Exact scalar checks of the fixed-word curvature inequalities."""
from fractions import Fraction
def a(x):return Fraction(str(x))
n=128
# Evaluate at 128. For higher n each kappa factor is paired with at least n^(-1/2).
def main():
    c=a(4.3);h=8*c
    s=a(3.27);r=a(5.82)
    eps=a(6.29);lo=a(6.28)
    l=a(11.31)
    assert l*l<n
    assert a(.923)**2>a(.85)
    assert a(1.01)**2>Fraction(128,126)
    assert r>a(1.415)*a(1.8)+a(.653)*5
    Y=2*h+eps*r
    assert Y<106 and Y/n**2<a(.0065) and h/n**2<a(.0021)
    assert 4-a(.0065)**2>a(1.999)**2 and a(1.999)**3*a(.501)>4
    assert 106/a(1.999)<54
    assert 1+54*h/n**4<a(1.00002)
    assert 2*11*h/n**2+a(1.01)*eps*r<38
    assert max(a(.501)*(h/n**2)**2,a(.501)*h/n**2,a(.501)*2*h/n**2+54/n**2+h/n**2)<a(.01)
    # hh at b=0 (D-D^2/2), plus perturbations. |F''(Y)+.5|<=Y².
    assert 11+(4*Y*Y+3*h*h+2*54*h)/n**2<20
    assert a(1.571)+16/a(n)+a(.16)*(16/a(n))**2+38*h/(lo*n**2)+54*r/n**2<a(1.8)
    # D' sup 13.1/n² and rms 18.51/n^(5/2)
    assert 4*s<a(13.1) and s*s*32<a(18.51)**2
    q=(a(1.00002)*a(18.51)/(lo*l)+38*a(1.01)/(lo*n)+54*a(.923)/(n*l))/(1-54/a(n)**2)
    assert q<a(.35)
    pp=a(.923)+a(.35)/l
    pm=a(.653)+a(1.415)*a(.35)/n
    assert pp<a(.955) and pm<a(.658)
    # D'' in L² and L¹
    D2=a(1.00002)*4*a(5.657)/(2*lo*l)
    D1=a(1.00002)*32/(2*lo*n)
    # three terms with D', plus hh
    sm=a(.01)*a(13.1)/lo*(a(18.51)/(n*n*l)+2*a(1.01)/n+2*eps*pp/(n*l))+20*c*a(1.01)/(lo*n**2)
    cr2=a(2.02)*c*pp/l
    cr1=a(2.02)*a(1.01)*pp/l
    rr2=a(.501)*eps*pp*pm/l
    rr1=a(.501)*eps*pp*pp/n
    q2=(D2+sm+cr2+rr2)/(1-54/a(n)**2)
    q1=D1+sm+cr1+rr1+54*q2/n**2
    assert q2<a(1.10) and q1<a(.225)
    vq=a(.251)*q*q+a(.63)*a(1.8)*q1
    assert vq<a(.29)
    # direct log derivative cost
    z=a(.64)*8/n+h/n**2
    x=(1+a(1.415))*a(1.8)/n
    e=z+x+a(.653)*5/n
    u=8/a(n)*(1+a(1.4)*h/n**2)
    el=u+a(.708)*a(1.8)+a(1.234)*5/n
    assert e<a(.104) and el<a(1.40)
    # d' error, d'' norm and d quadratic perturbation
    dr=2*h/n**2
    d2=2*c/n+c/n*(a(1.01)*a(.708)+c*8/n**2)
    assert d2<a(.1)
    dav=a(.509)*(h/n**2)**2+2*(2+dr)*dr+2*u*d2
    assert dav<a(.04)
    # z' squared norm via splitting into even, odd. use norm on two variables
    # ||(1+dr)u||²+||sqrt(1.52)v+q/sqrt(2)||² <= 1.52+2*1.234*q/sqrt2+q²/2
    z1=a(1.52)+2*a(1.234)*a(.708)*q+q*q/2
    z2=d2+a(.708)*q2
    rem=2*((1-e)**(-2)-1)*z1+2*z2*e/(1-e)*el
    assert -2+dav+vq+rem<-a(.2)
    print('q1p rms, q2p rms, q2p mean, Vpp',list(map(float,(q,q2,q1,vq))))
    print('sup, rms, derivative squared, second derivative, log remainder, upper curvature',list(map(float,(e,el,z1,z2,rem,-2+dav+vq+rem))))
if __name__=='__main__':main()
