# /// script
# requires-python = ">=3.13"
# dependencies = []
# ///
"""Independent, all-rational sign-model estimates for SELECTION.md."""
from fractions import Fraction as F
from math import factorial
p=F(3141592653589793,10**15)
p1=p+F(1,10**15)
tiny=F(1,10**12)
def atan_lower(x):
    return sum((-1)**j*x**(2*j+1)/(2*j+1) for j in range(16))
def atan_upper(x):
    return atan_lower(x)+x**33/33
assert p<16*atan_lower(F(1,5))-4*atan_upper(F(1,239))
assert p1>16*atan_upper(F(1,5))-4*atan_lower(F(1,239))
def chop(x):
    return F((x.numerator*10**22)//x.denominator,10**22)
def trig(x):
    # sin, cos. Each absolute error < 2e-22.
    assert 0<x<F("4.72")
    return tuple(chop(sum((-1)**j*x**(2*j+d)/factorial(2*j+d) for j in range(22))) for d in (1,0))
assert F('4.72')**44/factorial(44)<F(1,10**22)
def positive_log(x):
    assert 1<=x<=2
    z=(x-1)/(x+1)
    return chop(2*sum(z**(2*i+1)/(2*i+1) for i in range(25)))
assert 2*F(1,3)**51/(51*(1-F(1,9)))<F(1,10**23)
l2=positive_log(F(2))
def ln(x):
    assert F(1,10**6)<x<F("2.1")
    a=0
    while x>2:x/=2;a+=1
    while x<1:x*=2;a-=1
    assert abs(a)<=20
    return positive_log(x)+a*l2
def K(t):
    s,c=trig(t)
    u=ln(2*s)
    assert abs(u)<14
    return (-c*(1+u)+(p/2-t)*s)/2
def rhs(t):
    s,c=trig(3*t)
    u=c-2*K(t)
    return [max(abs(u),abs(b*s))+tiny for b in [F(1,2),F(1)]]
def upper(n):
    a=p/(2*n*n)
    assert ln(a)>F("-12.99")
    edges=[a*k*k for k in range(1,n+1)]
    prev=rhs(a)
    # First interval 0..a, tail p/2..pi/2
    out=[20*a+tiny]*2
    for x,y in zip(edges,edges[1:]):
        end=rhs(y)
        h=y-x
        rem=h**3*(36+(p1/(2*x))**2)/12
        out=[chop(u+h*(v+w)/2+rem)+F(1,10**21) for u,v,w in zip(out,prev,end)]
        prev=end
    return out
def test():
    J=upper(512)
    assert J[0]<F(".9") and J[1]<F("1.2075")
    print("supporting norm upper bounds (rounded up)",[(e*10**8).__ceil__()/10**8 for e in J])
    # Finite kernel sampling away from zero.
    for a,lo,hi in [(".262",".0040",".0044"),(".77","-.1991","-.19895"),(".78","-.19870","-.19860"),("1.31","-.0880","-.0877")]:
        u=K(F(a))
        assert F(lo)+tiny<u<F(hi)-tiny
        print("K at",a,"lies between",lo,hi)
    B=sum(F(1,j*j*(3*j+1)) for j in range(1,18,2))
    assert B-F(31,10**7)>F(".2655")
    assert F("1.571")**2/2*4<5
    assert (F(38,3)+2)*p1**2/6<25
    # Hu's third-harmonic test at the two endpoints.
    assert p1**2/48+F(21,25)**2/12<F(".2655")
    for d in [F(1,25),F(4,25)]:
        sq=F(1,5) if d==F(1,25) else F(2,5)
        W=p1**2/80+F(3,20)-F(5,16)*d+11*F("2.45")/60*d*sq+F(31,60)*d*d
        assert W<F(".2655")
    assert 32*(p/2)**2*F(".08")>6
    print("Trial lower bound before rounding errors",float(B))
if __name__=='__main__':test()
