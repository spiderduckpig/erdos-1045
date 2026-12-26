# /// script
# requires-python = ">=3.13"
# dependencies = []
# ///
"""Bernstein certificates for the large-order supersolution. No external libraries."""
from fractions import Fraction as F
from math import comb
from bridge_integer import PL,PH,U

def add(*items):
    out=[F(0) for _ in range(max(len(p)for p in items))]
    for p in items:
        for i,v in enumerate(p):
            out[i]+=v
    return out
def mul(p,q):
    s=[F(0)]*(len(p)+len(q)-1)
    for i,x in enumerate(p):
        for j,y in enumerate(q):
            s[i+j]+=x*y
    return s
def sc(c,p):
    return [c*v for v in p]
def sub(p,a,b):
    # P(a+bt)
    q=[F()]
    for c in p[::-1]:
        q=add([c],mul(q,[a,b]))
    return q[:-1]
def bern(p,a,b):
    q=sub(p,a,b-a)
    n=len(q)-1
    vals=[sum(q[i]*F(comb(k,i),comb(n,i))for i in range(k+1))for k in range(n+1)]
    return min(vals)
lo=F(PL,U)
hi=F(PH,U)
def sinc_lower(z):
    return 1-z*z/6+z**4/120-z**6/5040
def prove():
    N,Binc=128,F(".0046")
    # Variable y=4x.
    H=[F(i,10**6) for i in [56910,-50711,16451,-43367,24822,-63410,59331]]
    M=[1,0,lo**2/240]
    L=[1,0,-(hi/4)**2/6,0,(hi/4)**4/120,0,-(hi/4)**6/5040]
    S=sc(lo**2,mul(L,L))
    J=add([1],mul([0,0,F(151,1600)],S)) # J_upper*S
    x=[0,F(1,4)]
    A0=[v*(j-3)*(j-4)for j,v in enumerate(H)]
    outer=add(A0,mul([0,0,(lo*sinc_lower(hi/N))**2/4],H))
    # [M*(A0+4π²x²sinc² H)-12(H+xJ)]S
    rhs=add(mul(H,S),mul(x,J))
    p=add(mul(mul(M,outer),S),sc(-12,rhs))
    assert p[0]==0
    # B(x)
    Bs=[[F('.2132')+Binc,F('-.365')/4,F('.425')/16],[F('.166')+Binc],[F('.012')+Binc,F('.76')/4]]
    checks=[]
    def claim(name,p,a=0,b=1,splits=1):
        bounds=[bern(p,a+(b-a)*F(j,splits),a+(b-a)*F(j+1,splits))for j in range(splits)]
        if min(bounds)<=0:
            raise ArithmeticError((N,name,float(min(bounds)),bounds.index(min(bounds))))
        checks.append((name,float(min(bounds))))
    claim('sinc_lower',L)
    claim('H',H,0,1)

    claim('H upper',add([F('.058')],sc(-1,H)))
    assert 4*hi**2/16*F('.058') < F('.144')
    assert 18*H[0]+F(16,3)*H[1]-6*H[6] > F('.30')
    claim('comparison',p[1:],splits=32)
    cuts=[0,F(5,8),F(13,16),1]
    for k,B in enumerate(Bs):
        q=add(sc(lo,mul(B,mul(M,S))),sc(-12,rhs))
        claim('B'+str(k),q,cuts[k],cuts[k+1],splits=2)
    # y=1-r/n, y'=1+(4-r)/n, s=1/n. Show H(y)y'^3 >= H(y')y^3.
    for rem in range(4):
        y=[1,-rem]
        z=[1,4-rem]
        q=add(mul(sub(H,*y),mul(z,mul(z,z))),sc(-1,mul(sub(H,*z),mul(y,mul(y,y)))))
        assert q[0]==0
        claim('terminal'+str(rem),q[1:],0,F(1,N))
    print('N',N,'B increase',Binc,'H0',H[0],'H6',H[6])
    print(checks)
if __name__=='__main__':
    prove()
