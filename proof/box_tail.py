# /// script
# requires-python = ">=3.13"
# dependencies = []
# ///
"""Rational endpoint audit for BOX.md at n=4096 using sign_constants."""
from sign_constants import *
n=4096
d0=F(1,n)
b=2*p1/n
s=p1/n
Amax=p1/2/(1-s**2/8)
x=F(1,2)
assert p**2/3>F("3.28")
assert p1**2/(4*(1-s*s))<F("2.5")
assert 6*81<n
assert p1*p1/6<F("1.645")
assert p*p/6-p1**4/480>F("1.4")
assert F(328,100)*(x-d0)+F("1.4")>6*(x+d0)
assert (6*(1-x)+F("1.645"))*x+p1*p1/n<F("2.4")
assert F("1.4")**2*Amax**2<F(".025")**2*(2*n)
assert (4*Amax**2-p**2)/8<F("1e-6")
assert ((2*Amax/p)/(1-(7*s)**2/6))**2<F("1.00002")
B=sum(F(1,j*j*(3*j+1)) for j in range(1,18,2))
assert sum(F(1,3*j+1) for j in range(1,18,2))<1
assert B-F("1.234")/n-F(40,n*n)>F(".2652")
assert p1**2/48+F(".84")**2/12+F(".00002")<F(".2645")
for d,c in [(F(".05"),F(".245")),(F(".16"),F(".439"))]:
    assert 1>c*c>F("1.2")*d
    assert p1*p1/80+F("0.00002")+F(".15")*(1-d)**2-F("1.2")*d/120+F(11,30)*(c*d+d*d)<F(".264")
assert F("0.95")*F("1.3065")-F("1.2075")-F(".025")>F(".008")
assert 4*(p/2)*F(".008")*n>13
for a,y,z in [(F(".5"),F(".23"),F(".5")),(F(".45"),F(".37"),F(".5139")),(1,F(".5"),1),(1,1,F("1.3065"))]:
    for t in ([p/4] if y<a and a==F(".5") else [p/4,3*p/8] if y>F(".6") or a==F(".45") else [p/4]):
        sin,cos=trig(t)
        assert a*cos+y*sin>z+tiny

def bounds(start,end):
    step=(end-start)/128
    # |K'|<4 from the explicit expression on [0.26,1.32].
    assert F(".26")<start<end<F("1.32")
    v=[K(start+(i+F(1,2))*step) for i in range(128)]
    delta=2*step+tiny
    err=F("3.5")/(n*(trig(start)[0]-tiny))
    return min(v)-delta,max(v)+delta,err
near=bounds(p/12-b,p1/12)
first=bounds(p/4,p1/4+b)
last=bounds(5*p/12-b,5*p1/12)
bal=bounds(p/3-b/3,p1/3+b/3)
assert near[0]>F(".0044")>near[2]
assert first[1]+first[2]<-F(".19")
assert F(".19")*F(".707")>F(".5")*(1-p/4)
assert last[1]<-F(".087") and last[1]+last[2]<-F(".083")
glo=-32*(p/2)**2*(bal[1]+bal[2])
ghi=-32*Amax**2*(bal[0]-bal[2])
assert 8<glo<ghi<13
assert 64*(p/2)**2*F(".083")>13
print('Uniform scaled gap, n>=4096, in units 1e-6',int(glo*10**6),int(ghi*10**6)+1)
print('Verified lower sign energy margin in units 1e-7',int(10**7*(B-F("1.234")/n-F(40,n*n)-F(".2652"))))
print('Large-order endpoint checks passed.')
